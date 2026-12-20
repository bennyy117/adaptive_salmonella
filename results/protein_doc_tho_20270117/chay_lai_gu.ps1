# Chay lai 4 tho GU sau khi may mat dien luc 13:21 (12/12/2026). Tho tu bo qua bo gen da co tep ket qua.
$goc = "C:\Users\naryl\Downloads\salmonella\salmonella"
foreach ($w in 0..3) {
  $cmd = "cmd.exe /c C:\Python313\python.exe -P code\gr1_era\gu_chay.py $w 4 > results\protein_doc_tho_20270117\gu_stdout_$w.txt 2>&1"
  $r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine=$cmd; CurrentDirectory=$goc}
  "tho $w pid $($r.ProcessId) ma $($r.ReturnValue)"
}
