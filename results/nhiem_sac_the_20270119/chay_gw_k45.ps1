# Mot luong rieng chi cho k=45 (k%46==45), de ba bo gen cuoi cung chay cung luc
$goc = "C:\Users\naryl\Downloads\salmonella\salmonella"
$si = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ CreateFlags = [uint32]0x200; ShowWindow = [uint16]0 }
$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine="C:\Python313\pythonw.exe -P code\gr1_era\gw_chay.py 45 46"; CurrentDirectory=$goc; ProcessStartupInformation=$si}
"luong k45 pid $($r.ProcessId) ma $($r.ReturnValue)"
