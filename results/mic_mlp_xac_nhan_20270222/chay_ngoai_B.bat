@echo off
cd /d C:\Users\naryl\Downloads\salmonella\salmonella
C:\Python313\python.exe code\gr1_mic\hap_mlp.py --khung ngoai --thuoc "chloramphenicol,ciprofloxacin,gentamicin" --ten B > results\mic_mlp_xac_nhan_20270222\chay_ngoai_B.log 2>&1
