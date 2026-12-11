from contextlib import asynccontextmanager
from datetime import datetime, timedelta, timezone
from enum import Enum
import sqlite3
from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import HTMLResponse
from pydantic import BaseModel, Field, field_validator


DB_PATH = "antibiogram.db"
RESISTANCE_ALERT_THRESHOLD = 20.0


class Susceptibility(str, Enum):
    S = "S"
    I = "I"
    R = "R"


class CultureResultIn(BaseModel):
    district_code: str = Field(..., min_length=2, max_length=24)
    specimen_date: datetime = Field(default_factory=lambda: datetime.now(timezone.utc))
    organism: str = Field(..., min_length=2, max_length=120)
    antibiotic: str = Field(..., min_length=2, max_length=120)
    susceptibility: Susceptibility

    @field_validator("organism", "antibiotic")
    @classmethod
    def normalize_label(cls, v: str) -> str:
        cleaned = " ".join(v.strip().split())
        if not cleaned:
            raise ValueError("Value cannot be blank")
        return cleaned.title() if cleaned.islower() else cleaned

    @field_validator("district_code")
    @classmethod
    def normalize_district(cls, v: str) -> str:
        return v.strip().upper()


class BatchIngestIn(BaseModel):
    records: list[CultureResultIn] = Field(..., min_length=1, max_length=1000)


class AntibioticStat(BaseModel):
    antibiotic: str
    total_tested: int
    susceptible_count: int
    intermediate_count: int
    resistant_count: int
    susceptibility_pct: float
    resistance_pct: float
    resistance_spike_alert: bool


class AntibiogramResponse(BaseModel):
    district_code: str
    organism: str
    window_days: int
    total_isolates_evaluated: int
    antibiotics: list[AntibioticStat]


class RecommendationItem(BaseModel):
    rank: int
    antibiotic: str
    susceptibility_pct: float
    resistance_pct: float
    sample_size: int
    stewardship_note: str


def get_conn() -> sqlite3.Connection:
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    return conn


def init_and_seed_db() -> None:
    with get_conn() as conn:
        conn.execute(
            """
            CREATE TABLE IF NOT EXISTS culture_results (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                district_code TEXT NOT NULL,
                specimen_date TEXT NOT NULL,
                organism TEXT NOT NULL,
                antibiotic TEXT NOT NULL,
                susceptibility TEXT NOT NULL CHECK (susceptibility IN ('S', 'I', 'R')),
                created_at TEXT NOT NULL
            )
            """
        )
        conn.execute(
            """
            CREATE INDEX IF NOT EXISTS idx_lookup
            ON culture_results (district_code, organism, specimen_date)
            """
        )
        count = conn.execute("SELECT COUNT(*) FROM culture_results").fetchone()[0]
        if count == 0:
            now = datetime.now(timezone.utc)
            now_iso = now.isoformat()
            seed_rows = []
            samples = [
                ("23000", "Escherichia coli", "Nitrofurantoin", ["S"] * 18 + ["R"] * 2),
                ("23000", "Escherichia coli", "Fosfomycin", ["S"] * 19 + ["R"] * 1),
                ("23000", "Escherichia coli", "Cefixime", ["S"] * 16 + ["I"] * 1 + ["R"] * 3),
                ("23000", "Escherichia coli", "Ciprofloxacin", ["S"] * 13 + ["I"] * 1 + ["R"] * 6),
                ("23000", "Escherichia coli", "Amoxicillin-Clavulanate", ["S"] * 12 + ["I"] * 2 + ["R"] * 6),
                ("23000", "Staphylococcus aureus", "Doxycycline", ["S"] * 17 + ["R"] * 3),
                ("23000", "Staphylococcus aureus", "Clindamycin", ["S"] * 15 + ["R"] * 5),
                ("23000", "Staphylococcus aureus", "Azithromycin", ["S"] * 11 + ["R"] * 9),
                ("10000", "Escherichia coli", "Nitrofurantoin", ["S"] * 19 + ["R"] * 1),
                ("10000", "Escherichia coli", "Ciprofloxacin", ["S"] * 17 + ["R"] * 3),
            ]
            for district, org, abx, outcomes in samples:
                for idx, susc in enumerate(outcomes):
                    spec_dt = (now - timedelta(days=idx % 45)).isoformat()
                    seed_rows.append((district, spec_dt, org, abx, susc, now_iso))
            conn.executemany(
                """
                INSERT INTO culture_results
                    (district_code, specimen_date, organism, antibiotic, susceptibility, created_at)
                VALUES (?, ?, ?, ?, ?, ?)
                """,
                seed_rows,
            )


@asynccontextmanager
async def lifespan(app: FastAPI):
    init_and_seed_db()
    yield


app = FastAPI(
    title="Local Antibiogram Micro-Tracker",
    version="0.2.0",
    lifespan=lifespan,
)


def compute_antibiogram(
    district_code: str,
    organism: str,
    window_days: int = 90,
    min_isolates: int = 1,
) -> AntibiogramResponse:
    cutoff = (datetime.now(timezone.utc) - timedelta(days=window_days)).isoformat()
    norm_district = district_code.strip().upper()
    norm_org = organism.strip()

    with get_conn() as conn:
        rows = conn.execute(
            """
            SELECT antibiotic, susceptibility, COUNT(*) AS cnt
            FROM culture_results
            WHERE UPPER(district_code) = ?
              AND LOWER(organism) = LOWER(?)
              AND specimen_date >= ?
            GROUP BY antibiotic, susceptibility
            """,
            (norm_district, norm_org, cutoff),
        ).fetchall()

        canonical_org = norm_org
        if rows:
            org_row = conn.execute(
                """
                SELECT organism FROM culture_results
                WHERE UPPER(district_code) = ? AND LOWER(organism) = LOWER(?)
                LIMIT 1
                """,
                (norm_district, norm_org),
            ).fetchone()
            if org_row:
                canonical_org = org_row["organism"]

    by_abx: dict[str, dict[str, int]] = {}
    for r in rows:
        abx = r["antibiotic"]
        susc = r["susceptibility"]
        cnt = int(r["cnt"])
        by_abx.setdefault(abx, {"S": 0, "I": 0, "R": 0})
        by_abx[abx][susc] += cnt

    stats: list[AntibioticStat] = []
    max_total = 0

    for abx, counts in by_abx.items():
        total = counts["S"] + counts["I"] + counts["R"]
        if total < min_isolates:
            continue
        max_total = max(max_total, total)
        susc_pct = round((counts["S"] / total) * 100.0, 1)
        res_pct = round((counts["R"] / total) * 100.0, 1)
        stats.append(
            AntibioticStat(
                antibiotic=abx,
                total_tested=total,
                susceptible_count=counts["S"],
                intermediate_count=counts["I"],
                resistant_count=counts["R"],
                susceptibility_pct=susc_pct,
                resistance_pct=res_pct,
                resistance_spike_alert=res_pct >= RESISTANCE_ALERT_THRESHOLD,
            )
        )

    stats.sort(key=lambda x: (-x.susceptibility_pct, -x.total_tested, x.antibiotic))

    return AntibiogramResponse(
        district_code=norm_district,
        organism=canonical_org,
        window_days=window_days,
        total_isolates_evaluated=max_total,
        antibiotics=stats,
    )


@app.get("/meta")
def get_metadata() -> dict:
    with get_conn() as conn:
        districts = [
            r[0]
            for r in conn.execute(
                "SELECT DISTINCT district_code FROM culture_results ORDER BY district_code"
            ).fetchall()
        ]
        organisms = [
            r[0]
            for r in conn.execute(
                "SELECT DISTINCT organism FROM culture_results ORDER BY organism"
            ).fetchall()
        ]
        total_records = conn.execute("SELECT COUNT(*) FROM culture_results").fetchone()[0]
    return {
        "districts": districts,
        "organisms": organisms,
        "total_records": total_records,
        "alert_threshold_pct": RESISTANCE_ALERT_THRESHOLD,
    }


@app.post("/ingest", status_code=201)
def ingest_single(record: CultureResultIn) -> dict:
    now_iso = datetime.now(timezone.utc).isoformat()
    spec_iso = (
        record.specimen_date.astimezone(timezone.utc).isoformat()
        if record.specimen_date.tzinfo
        else record.specimen_date.replace(tzinfo=timezone.utc).isoformat()
    )
    with get_conn() as conn:
        cur = conn.execute(
            """
            INSERT INTO culture_results
                (district_code, specimen_date, organism, antibiotic, susceptibility, created_at)
            VALUES (?, ?, ?, ?, ?, ?)
            """,
            (
                record.district_code,
                spec_iso,
                record.organism,
                record.antibiotic,
                record.susceptibility.value,
                now_iso,
            ),
        )
    return {"inserted_id": cur.lastrowid, "status": "ok"}


@app.post("/ingest/batch", status_code=201)
def ingest_batch(payload: BatchIngestIn) -> dict:
    now_iso = datetime.now(timezone.utc).isoformat()
    rows_to_insert = []
    for rec in payload.records:
        spec_iso = (
            rec.specimen_date.astimezone(timezone.utc).isoformat()
            if rec.specimen_date.tzinfo
            else rec.specimen_date.replace(tzinfo=timezone.utc).isoformat()
        )
        rows_to_insert.append(
            (
                rec.district_code,
                spec_iso,
                rec.organism,
                rec.antibiotic,
                rec.susceptibility.value,
                now_iso,
            )
        )
    with get_conn() as conn:
        conn.executemany(
            """
            INSERT INTO culture_results
                (district_code, specimen_date, organism, antibiotic, susceptibility, created_at)
            VALUES (?, ?, ?, ?, ?, ?)
            """,
            rows_to_insert,
        )
    return {"inserted_count": len(rows_to_insert), "status": "ok"}


@app.get("/antibiogram", response_model=AntibiogramResponse)
def get_antibiogram(
    district_code: str = Query(..., min_length=2),
    organism: str = Query(..., min_length=2),
    window_days: int = Query(90, ge=1, le=365),
    min_isolates: int = Query(1, ge=1, le=500),
) -> AntibiogramResponse:
    return compute_antibiogram(district_code, organism, window_days, min_isolates)


@app.get("/lookup", response_model=list[RecommendationItem])
def clinician_lookup(
    district_code: str = Query(..., min_length=2),
    organism: str = Query(..., min_length=2),
    window_days: int = Query(90, ge=1, le=365),
    min_susceptibility_pct: float = Query(0.0, ge=0.0, le=100.0),
) -> list[RecommendationItem]:
    abx_data = compute_antibiogram(district_code, organism, window_days, min_isolates=1)
    if not abx_data.antibiotics:
        raise HTTPException(
            status_code=404,
            detail="No recent susceptibility data found for this district and organism.",
        )

    recs: list[RecommendationItem] = []
    for item in abx_data.antibiotics:
        if item.susceptibility_pct < min_susceptibility_pct:
            continue
        if item.resistance_spike_alert:
            note = f"Caution: local resistance is {item.resistance_pct}% (>= {RESISTANCE_ALERT_THRESHOLD}% alert threshold)."
        elif item.susceptibility_pct >= 85.0:
            note = "Strong local susceptibility; verify clinical guidelines & patient allergies."
        else:
            note = "Moderate local susceptibility; consider alternatives or culture-guided therapy."

        recs.append(
            RecommendationItem(
                rank=len(recs) + 1,
                antibiotic=item.antibiotic,
                susceptibility_pct=item.susceptibility_pct,
                resistance_pct=item.resistance_pct,
                sample_size=item.total_tested,
                stewardship_note=note,
            )
        )

    return recs


DASHBOARD_HTML = """<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>Local Antibiogram &amp; Stewardship Tracker</title>
  <style>
    :root {
      --bg: #f4f7f9;
      --card: #ffffff;
      --text: #14212b;
      --muted: #5a6b7b;
      --border: #dce4ec;
      --primary: #0f766e;
      --primary-hover: #0d5e58;
      --green: #15803d;
      --green-bg: #dcfce7;
      --amber: #b45309;
      --amber-bg: #fef3c7;
      --red: #b91c1c;
      --red-bg: #fee2e2;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
      background: var(--bg);
      color: var(--text);
      line-height: 1.5;
    }
    header {
      background: #0f2937;
      color: #fff;
      padding: 1.25rem 2rem;
      display: flex;
      justify-content: space-between;
      align-items: center;
      flex-wrap: wrap;
      gap: 1rem;
    }
    header h1 {
      margin: 0;
      font-size: 1.25rem;
      font-weight: 600;
    }
    header p {
      margin: 0.2rem 0 0;
      font-size: 0.85rem;
      color: #b4c6d4;
    }
    .pill-stat {
      background: rgba(255,255,255,0.12);
      padding: 0.4rem 0.85rem;
      border-radius: 999px;
      font-size: 0.85rem;
    }
    .container {
      max-width: 1120px;
      margin: 1.5rem auto;
      padding: 0 1rem;
      display: grid;
      grid-template-columns: 1fr;
      gap: 1.5rem;
    }
    @media (min-width: 900px) {
      .container { grid-template-columns: 2fr 1fr; }
    }
    .card {
      background: var(--card);
      border: 1px solid var(--border);
      border-radius: 10px;
      padding: 1.25rem 1.5rem;
      box-shadow: 0 1px 3px rgba(0,0,0,0.04);
    }
    .card h2 {
      margin: 0 0 1rem;
      font-size: 1.05rem;
      color: #0f2937;
      border-bottom: 1px solid var(--border);
      padding-bottom: 0.6rem;
    }
    .controls {
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
      gap: 0.75rem;
      margin-bottom: 1.25rem;
      align-items: end;
    }
    label {
      display: block;
      font-size: 0.8rem;
      font-weight: 600;
      color: var(--muted);
      margin-bottom: 0.3rem;
    }
    input, select, button {
      width: 100%;
      padding: 0.55rem 0.7rem;
      border: 1px solid var(--border);
      border-radius: 6px;
      font-size: 0.9rem;
      background: #fff;
      color: var(--text);
    }
    button {
      background: var(--primary);
      color: #fff;
      border: none;
      font-weight: 600;
      cursor: pointer;
      transition: background 0.15s;
    }
    button:hover { background: var(--primary-hover); }
    .abx-row {
      border: 1px solid var(--border);
      border-radius: 8px;
      padding: 0.9rem 1rem;
      margin-bottom: 0.75rem;
    }
    .abx-top {
      display: flex;
      justify-content: space-between;
      align-items: center;
      gap: 0.5rem;
      flex-wrap: wrap;
      margin-bottom: 0.45rem;
    }
    .abx-name {
      font-weight: 700;
      font-size: 1rem;
    }
    .badge {
      font-size: 0.75rem;
      font-weight: 700;
      padding: 0.2rem 0.55rem;
      border-radius: 999px;
    }
    .badge-green { background: var(--green-bg); color: var(--green); }
    .badge-amber { background: var(--amber-bg); color: var(--amber); }
    .badge-red { background: var(--red-bg); color: var(--red); }
    .bar-track {
      height: 10px;
      background: #e2e8f0;
      border-radius: 999px;
      overflow: hidden;
      display: flex;
      margin: 0.4rem 0;
    }
    .bar-s { background: #16a34a; }
    .bar-i { background: #f59e0b; }
    .bar-r { background: #dc2626; }
    .abx-meta {
      display: flex;
      justify-content: space-between;
      font-size: 0.82rem;
      color: var(--muted);
      flex-wrap: wrap;
      gap: 0.5rem;
    }
    .note {
      margin-top: 0.45rem;
      font-size: 0.83rem;
      color: #334155;
    }
    .form-stack {
      display: flex;
      flex-direction: column;
      gap: 0.8rem;
    }
    .toast {
      margin-top: 0.75rem;
      padding: 0.6rem 0.8rem;
      border-radius: 6px;
      font-size: 0.85rem;
      display: none;
    }
    .toast.ok { display: block; background: var(--green-bg); color: var(--green); }
    .toast.err { display: block; background: var(--red-bg); color: var(--red); }
    .empty {
      text-align: center;
      color: var(--muted);
      padding: 2rem 1rem;
      border: 1px dashed var(--border);
      border-radius: 8px;
    }
    .disclaimer {
      max-width: 1120px;
      margin: 0 auto 2rem;
      padding: 0 1rem;
      font-size: 0.8rem;
      color: var(--muted);
    }
  </style>
</head>
<body>
  <header>
    <div>
      <h1>Local Antibiogram &amp; Stewardship Micro-Tracker</h1>
      <p>Hyper-local outpatient antibiotic susceptibility surveillance (Zero patient PII)</p>
    </div>
    <div class="pill-stat" id="metaBadge">Loading lab records...</div>
  </header>

  <main class="container">
    <section class="card">
      <h2>Clinician Prescribing Lookup &amp; Local Resistance</h2>
      <div class="controls">
        <div>
          <label for="districtSelect">District / Postal Code</label>
          <input id="districtSelect" list="districtList" value="23000" placeholder="e.g. 23000" />
          <datalist id="districtList"></datalist>
        </div>
        <div>
          <label for="organismSelect">Suspected Pathogen</label>
          <input id="organismSelect" list="organismList" value="Escherichia coli" placeholder="e.g. Escherichia coli" />
          <datalist id="organismList"></datalist>
        </div>
        <div>
          <label for="windowSelect">Rolling Window</label>
          <select id="windowSelect">
            <option value="30">Last 30 days</option>
            <option value="90" selected>Last 90 days</option>
            <option value="180">Last 180 days</option>
          </select>
        </div>
        <div>
          <button id="searchBtn" type="button">Check Local Rates</button>
        </div>
      </div>

      <div id="resultsContainer"></div>
    </section>

    <aside class="card">
      <h2>Log Lab Culture Result</h2>
      <form id="ingestForm" class="form-stack">
        <div>
          <label for="inDistrict">District / Postal Code</label>
          <input id="inDistrict" required value="23000" placeholder="e.g. 23000" />
        </div>
        <div>
          <label for="inOrganism">Isolated Organism</label>
          <input id="inOrganism" required list="organismList" placeholder="e.g. Escherichia coli" />
        </div>
        <div>
          <label for="inAntibiotic">Antibiotic Tested</label>
          <input id="inAntibiotic" required placeholder="e.g. Ciprofloxacin" />
        </div>
        <div>
          <label for="inSusc">Susceptibility Result</label>
          <select id="inSusc">
            <option value="S">S — Susceptible (Effective)</option>
            <option value="I">I — Intermediate</option>
            <option value="R">R — Resistant (Failing)</option>
          </select>
        </div>
        <button type="submit">Submit Culture Result</button>
      </form>
      <div id="ingestToast" class="toast"></div>
    </aside>
  </main>

  <p class="disclaimer">
    Clinical Decision Support Prototype: Aggregates anonymized lab susceptibility trends to assist antibiotic stewardship. Always verify against patient allergies, renal function, pregnancy status, and national clinical guidelines.
  </p>

  <script>
    async function loadMeta() {
      const res = await fetch('/meta');
      if (!res.ok) return;
      const data = await res.json();
      document.getElementById('metaBadge').textContent =
        `${data.total_records} Lab Isolates Tracked • ${data.districts.length} Districts`;

      const dList = document.getElementById('districtList');
      dList.innerHTML = data.districts.map(d => `<option value="${d}"></option>`).join('');

      const oList = document.getElementById('organismList');
      oList.innerHTML = data.organisms.map(o => `<option value="${o}"></option>`).join('');
    }

    async function runLookup() {
      const district = document.getElementById('districtSelect').value.trim();
      const organism = document.getElementById('organismSelect').value.trim();
      const windowDays = document.getElementById('windowSelect').value;
      const container = document.getElementById('resultsContainer');

      if (!district || !organism) return;
      container.innerHTML = '<div class="empty">Loading local antibiogram...</div>';

      const params = new URLSearchParams({
        district_code: district,
        organism: organism,
        window_days: windowDays
      });

      const res = await fetch(`/antibiogram?${params.toString()}`);
      if (!res.ok) {
        container.innerHTML = '<div class="empty">Error retrieving data.</div>';
        return;
      }
      const data = await res.json();

      if (!data.antibiotics || data.antibiotics.length === 0) {
        container.innerHTML = `<div class="empty">No lab culture isolates recorded for <strong>${organism}</strong> in district <strong>${district}</strong> within the last ${windowDays} days.</div>`;
        return;
      }

      container.innerHTML = data.antibiotics.map((item, idx) => {
        const iPct = Math.max(0, (100 - item.susceptibility_pct - item.resistance_pct)).toFixed(1);
        let badgeHtml = `<span class="badge badge-green">#${idx + 1} Preferred (${item.susceptibility_pct}% S)</span>`;
        let note = 'High local susceptibility in selected window.';

        if (item.resistance_spike_alert) {
          badgeHtml = `<span class="badge badge-red">Resistance Alert: ${item.resistance_pct}% R</span>`;
          note = `Caution: Local resistance exceeds 20% threshold (${item.resistant_count}/${item.total_tested} resistant).`;
        } else if (item.susceptibility_pct < 85) {
          badgeHtml = `<span class="badge badge-amber">Moderate (${item.susceptibility_pct}% S)</span>`;
          note = 'Moderate susceptibility; confirm with patient-specific culture when possible.';
        }

        return `
          <div class="abx-row">
            <div class="abx-top">
              <span class="abx-name">${item.antibiotic}</span>
              ${badgeHtml}
            </div>
            <div class="bar-track" title="Green: Susceptible | Amber: Intermediate | Red: Resistant">
              <div class="bar-s" style="width:${item.susceptibility_pct}%"></div>
              <div class="bar-i" style="width:${iPct}%"></div>
              <div class="bar-r" style="width:${item.resistance_pct}%"></div>
            </div>
            <div class="abx-meta">
              <span><strong>${item.susceptibility_pct}%</strong> Susceptible (${item.susceptible_count}) • <strong>${item.resistance_pct}%</strong> Resistant (${item.resistant_count})</span>
              <span>Sample: n = ${item.total_tested}</span>
            </div>
            <div class="note">${note}</div>
          </div>
        `;
      }).join('');
    }

    document.getElementById('searchBtn').addEventListener('click', runLookup);

    document.getElementById('ingestForm').addEventListener('submit', async (e) => {
      e.preventDefault();
      const toast = document.getElementById('ingestToast');
      toast.className = 'toast';

      const payload = {
        district_code: document.getElementById('inDistrict').value,
        organism: document.getElementById('inOrganism').value,
        antibiotic: document.getElementById('inAntibiotic').value,
        susceptibility: document.getElementById('inSusc').value
      };

      const res = await fetch('/ingest', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(payload)
      });

      if (res.ok) {
        toast.textContent = `Saved: ${payload.organism} vs ${payload.antibiotic} (${payload.susceptibility}) in ${payload.district_code.toUpperCase()}.`;
        toast.className = 'toast ok';
        document.getElementById('districtSelect').value = payload.district_code.toUpperCase();
        document.getElementById('organismSelect').value = payload.organism;
        await loadMeta();
        await runLookup();
      } else {
        toast.textContent = 'Failed to save result. Please check all fields.';
        toast.className = 'toast err';
      }
    });

    (async () => {
      await loadMeta();
      await runLookup();
    })();
  </script>
</body>
</html>
"""


@app.get("/", response_class=HTMLResponse)
def home() -> str:
    return DASHBOARD_HTML
