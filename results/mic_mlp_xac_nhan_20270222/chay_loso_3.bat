@echo off
cd /d C:\Users\naryl\Downloads\salmonella\salmonella
C:\Python313\python.exe code\gr1_mic\hap_mlp.py --khung loso --thuoc "gentamicin,nalidixic acid" --ten 3 > results\mic_mlp_xac_nhan_20270222\chay_loso_3.log 2>&1
