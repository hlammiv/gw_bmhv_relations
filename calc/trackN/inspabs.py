#!/usr/bin/env python3
# print INSPIRE abstracts for record ids: inspabs.py recid [recid...]
import sys, json, urllib.request, time
for r in sys.argv[1:]:
    req = urllib.request.Request("https://inspirehep.net/api/literature/%s?fields=titles,abstracts,authors.full_name,publication_info,arxiv_eprints,dois" % r, headers={"User-Agent": "litsweep/1.0"})
    m = json.load(urllib.request.urlopen(req, timeout=60))["metadata"]
    print("##", r, m["titles"][0]["title"], "|", "; ".join(a["full_name"] for a in m.get("authors", [])[:8]), "|", m.get("publication_info", [{}])[0], "|", m.get("arxiv_eprints"), m.get("dois", [{}])[0].get("value"))
    for a in m.get("abstracts", []): print("   ABS(%s): %s" % (a.get("source"), a["value"][:1800]))
    time.sleep(1)
