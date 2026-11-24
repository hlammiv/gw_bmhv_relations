#!/usr/bin/env python3
# INSPIRE literature search helper. usage: insp.py "<query>" [size]
import sys, json, urllib.request, urllib.parse, time
q = sys.argv[1]; size = sys.argv[2] if len(sys.argv) > 2 else "25"
sort = sys.argv[3] if len(sys.argv) > 3 else "mostrecent"
url = "https://inspirehep.net/api/literature?" + urllib.parse.urlencode({"q": q, "size": size, "sort": sort,
      "fields": "titles,authors.full_name,arxiv_eprints,publication_info,earliest_date,citation_count,control_number,dois"})
req = urllib.request.Request(url, headers={"User-Agent": "litsweep/1.0"})
d = json.load(urllib.request.urlopen(req, timeout=60))
print("total", d["hits"]["total"])
for h in d["hits"]["hits"]:
    m = h["metadata"]
    au = [a["full_name"] for a in m.get("authors", [])][:5]
    ax = m.get("arxiv_eprints", [{}])[0].get("value", "-")
    pi = m.get("publication_info", [{}])[0]
    j = "%s %s %s (%s)" % (pi.get("journal_title", ""), pi.get("journal_volume", ""), pi.get("page_start", pi.get("artid", "")), pi.get("year", ""))
    print(("%s | %s | %s | %s | %s | c=%s | rec=%s" % (ax, m.get("earliest_date", ""), "; ".join(a.split(",")[0] for a in au), m["titles"][0]["title"][:120], j, m.get("citation_count"), m.get("control_number")))[:230])
time.sleep(1)
