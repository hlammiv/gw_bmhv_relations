#!/usr/bin/env python3
# arXiv API helper. usage: arx.py id <id,id,...> | arx.py q "<search_query>" [max]
import sys, urllib.request, urllib.parse, time, re
mode = sys.argv[1]
if mode == "id":
    p = {"id_list": sys.argv[2], "max_results": "100"}
else:
    p = {"search_query": sys.argv[2], "max_results": sys.argv[3] if len(sys.argv) > 3 else "20", "sortBy": "submittedDate"}
url = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode(p)
req = urllib.request.Request(url, headers={"User-Agent": "litsweep/1.0"})
x = urllib.request.urlopen(req, timeout=60).read().decode()
for e in re.findall(r"<entry>(.*?)</entry>", x, re.S):
    g = lambda t: re.sub(r"\s+", " ", (re.search(r"<%s[^>]*>(.*?)</%s>" % (t, t), e, re.S) or [None, ""])[1]).strip()
    au = re.findall(r"<name>(.*?)</name>", e)
    print(g("id").replace("http://arxiv.org/abs/", ""), "|", g("published")[:10], "|", "; ".join(au[:6]), "|", g("title"))
    if "-a" in sys.argv: print("   ABS:", g("summary"))
    c = re.search(r"<arxiv:comment[^>]*>(.*?)</arxiv:comment>", e, re.S)
    j = re.search(r"<arxiv:journal_ref[^>]*>(.*?)</arxiv:journal_ref>", e, re.S)
    if c or j: print("   ", (c[1] if c else "")[:200].replace("\n"," "), "||", (j[1] if j else ""))
time.sleep(3)
