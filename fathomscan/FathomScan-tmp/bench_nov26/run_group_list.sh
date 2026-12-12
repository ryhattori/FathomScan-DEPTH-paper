cd /c/FathomScan-tmp/bench_nov26
PY="/c/Users/USER/miniconda3/envs/zaberscope/python.exe"
for tree in "C:/Users/USER/FathomScan" C:/FathomScan-tmp/repro-fix; do
  "$PY" group_cmp_list.py "$tree" slides_tips.txt 2>/dev/null | grep ^JSON | sed 's/^JSON//' > "gl_$(basename "$tree").json"
done
"$PY" - <<'PYEOF'
import json
a = json.load(open("gl_FathomScan.json")); b = json.load(open("gl_repro-fix.json"))
n = 0
for k in a:
    if a[k] != b.get(k):
        n += 1
        A_, B_ = a[k].get("boxes", []), b[k].get("boxes", [])
        ka = {tuple(x[:4]): x[4] for x in A_}; kb = {tuple(x[:4]): x[4] for x in B_}
        print(k[-60:], a[k].get("sections"), "->", b[k].get("sections"), a[k].get("error", ""), b[k].get("error", ""))
        for x in ka:
            if x not in kb: print("    gone", x, ka[x])
        for x in kb:
            if x not in ka: print("    new ", x, kb[x])
print(len(a), "slides;", n, "changed")
PYEOF
