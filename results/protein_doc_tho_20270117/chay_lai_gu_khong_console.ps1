# Chay lai 4 tho GU bang pythonw.exe, khong qua cmd.exe, khong co console: tien trinh khong nhan duoc Ctrl+C
# cua phien Claude Code (13/12/2026: luc 23:49 ba tho bi Ctrl+C dung luc nguoi dung go lenh /model).
$goc = "C:\Users\naryl\Downloads\salmonella\salmonella"
$si = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ CreateFlags = [uint32]0x200; ShowWindow = [uint16]0 }
foreach ($w in 0..3) {
  $cmd = "C:\Python313\pythonw.exe -P code\gr1_era\gu_chay.py $w 4"
  $r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine=$cmd; CurrentDirectory=$goc; ProcessStartupInformation=$si}
  "tho $w pid $($r.ProcessId) ma $($r.ReturnValue)"
}
