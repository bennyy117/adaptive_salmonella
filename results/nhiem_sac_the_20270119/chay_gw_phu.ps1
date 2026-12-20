# Mot tho phu cho phan k%8==1 (k=33, 41), chay song song voi tho 1 de xong nhanh hon. Tho tu bo qua bo gen da co tep.
$goc = "C:\Users\naryl\Downloads\salmonella\salmonella"
$si = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ CreateFlags = [uint32]0x200; ShowWindow = [uint16]0 }
$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine="C:\Python313\pythonw.exe -P code\gr1_era\gw_chay.py 1 8"; CurrentDirectory=$goc; ProcessStartupInformation=$si}
"tho phu pid $($r.ProcessId) ma $($r.ReturnValue)"
