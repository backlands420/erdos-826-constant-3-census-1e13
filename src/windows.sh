for lo in 100000000001 1000000000001 5000000000001 9999000000001; do
  hi=$((lo+999999999)); ./v826 $lo $hi 20 3 > win/v_$lo.txt &
done; wait
for lo in 100000000001 1000000000001 5000000000001 9999000000001; do
  hi=$((lo+999999999))
  grep '^SURVK' win/v_$lo.txt | awk '{print $2}' | sort -n > win/a_$lo
  { awk -v l=$lo -v h=$hi '$1>=l && $1<=h' c3_survivors_1e13.txt; awk -v l=$lo -v h=$hi '$2>=l && $2<=h && $3>20{print $2}' latefail.txt; } | sort -n > win/b_$lo
  if cmp -s win/a_$lo win/b_$lo; then r=SAME; else r=DIFF; fi
  echo "window [$lo, $hi]: sieve-without-lemma $(wc -l < win/a_$lo) numbers pass k<=20, census $(wc -l < win/b_$lo): $r"
done
