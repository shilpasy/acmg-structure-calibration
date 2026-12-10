"""s09: parse today's live ClinGen CSpec documents: panel status, last update, genes, PM1 text/strengths."""
import json, os, sys
d = sys.argv[1]
for f in sorted(os.listdir(d)):
    if not f.endswith(".json"): continue
    try:
        j = json.load(open(os.path.join(d, f)))
    except Exception as e:
        print(f"{f}: unreadable ({e})"); continue
    data = j.get("data", j)
    print(f"\n== {f[:-5]}  status={data.get('currentStatus')!r}  cspec={data.get('cspecStatus')!r}  "
          f"v{data.get('version')}  lastUpdated={data.get('lastUpdated')}")
    print(f"   {data.get('label','')[:110]}")
    for rs in data.get("ruleSets", []):
        genes = [g.get("label") for g in rs.get("genes", [])]
        for c in rs.get("criteriaCodes", []):
            if c.get("label") == "PM1":
                strengths = {s.get("label"): s.get("applicability", "?") for s in c.get("evidenceStrengths", [])}
                applicable = [k for k, v in strengths.items() if str(v).lower() != "not applicable"]
                strengths = "NOT APPLICABLE at every strength" if not applicable else f"applicable at: {applicable}"
                desc = " ".join(str(c.get("description", "")).split())
                print(f"   genes {genes}: PM1 strengths={strengths}")
                print(f"   PM1 text: {desc[:400]}")
