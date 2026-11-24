# MEM_GB=2
# HOURS=24
# J13d: three-loop lhs graphs (FORM 4.3.1 + Forcer, one thread); each X.frm writes X.res
set -u
for f in L3_*.frm; do
  t=${f%.frm}
  [ -s $t.res ] && continue
  s=$(date +%s)
  form -q -p $FORMPATH -t . $f > $t.log 2>&1 || echo "FAIL $t"
  echo "$t $(( $(date +%s) - s ))s"
done
echo ALLDONE
