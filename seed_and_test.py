from datetime import datetime, timedelta, timezone
import httpx

BASE_URL = "http://127.0.0.1:8000"


def main() -> None:
    now = datetime.now(timezone.utc)
    records = []

    # Simulate 20 E. coli isolates in district "23000" over the last 30 days:
    # - Nitrofurantoin: 18/20 Susceptible (90% S, 10% R)
    # - Ciprofloxacin: 14/20 Susceptible (70% S, 30% R -> triggers spike alert)
    for i in range(20):
        dt = (now - timedelta(days=i)).isoformat()
        nitro_susc = "S" if i < 18 else "R"
        cipro_susc = "S" if i < 14 else "R"
        records.append(
            {
                "district_code": "23000",
                "specimen_date": dt,
                "organism": "Escherichia coli",
                "antibiotic": "Nitrofurantoin",
                "susceptibility": nitro_susc,
            }
        )
        records.append(
            {
                "district_code": "23000",
                "specimen_date": dt,
                "organism": "Escherichia coli",
                "antibiotic": "Ciprofloxacin",
                "susceptibility": cipro_susc,
            }
        )

    with httpx.Client(base_url=BASE_URL, timeout=10.0) as client:
        r_ingest = client.post("/ingest/batch", json={"records": records})
        r_ingest.raise_for_status()
        print("Ingest response:", r_ingest.json())

        r_abx = client.get(
            "/antibiogram",
            params={"district_code": "23000", "organism": "Escherichia coli", "window_days": 90},
        )
        r_abx.raise_for_status()
        print("\nAntibiogram:")
        for row in r_abx.json()["antibiotics"]:
            print(" ", row)

        r_lookup = client.get(
            "/lookup",
            params={
                "district_code": "23000",
                "organism": "Escherichia coli",
                "min_susceptibility_pct": 50.0,
            },
        )
        r_lookup.raise_for_status()
        print("\nClinician Lookup:")
        for rec in r_lookup.json():
            print(" ", rec)


if __name__ == "__main__":
    main()
