# Chay 4 tho GW bang pythonw (khong console), sau khi dot GU xong
$goc = "C:\Users\naryl\Downloads\salmonella\salmonella"
$si = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ CreateFlags = [uint32]0x200; ShowWindow = [uint16]0 }
foreach ($w in 0..3) {
  $r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine="C:\Python313\pythonw.exe -P code\gr1_era\gw_chay.py $w 4"; CurrentDirectory=$goc; ProcessStartupInformation=$si}
  "tho $w pid $($r.ProcessId) ma $($r.ReturnValue)"
}
