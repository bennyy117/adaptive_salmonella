# Chay hieu chinh GW bang pythonw, khong console (13/12/2026)
$goc = "C:\Users\naryl\Downloads\salmonella\salmonella"
$si = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ CreateFlags = [uint32]0x200; ShowWindow = [uint16]0 }
$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine="C:\Python313\pythonw.exe -P code\gr1_era\gw_hieu_chinh_chay.py"; CurrentDirectory=$goc; ProcessStartupInformation=$si}
"hieu chinh pid $($r.ProcessId) ma $($r.ReturnValue)"
