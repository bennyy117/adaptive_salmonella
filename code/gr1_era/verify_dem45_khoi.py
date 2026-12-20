
# Khoi tinh lai doc lap cho dem 45 (dot GF): dem lai so bo gen xet va so doi chung khop lang gieng tu bang ket qua theo bo gen, so voi bang chon.
print("=" * 25, "dem thu bon muoi lam: kieu gene co khop khang sinh do cua luot ben canh khong (GF)")
E33 = ROOT / "results/lang_gieng_kh_20270102"
_X45 = pd.read_csv(E33 / "gf_xet.csv", dtype=str)
_K45 = pd.read_csv(E33 / "gf_ket_qua_bo_gen.csv", dtype=str)
check("GF: so bo gen co o sai ngoai bo xoay trong du an", int((_X45.vai == "co_o_sai").sum()), 7)
check("GF: doi chung du dieu kien", int(((_K45.vai == "doi_chung") & (_K45.du == "True")).sum()), 100)
check("GF2: doi chung khop lang gieng", int(((_K45.vai == "doi_chung") & (_K45.khop_lang_gieng == "True")).sum()), 55)
check("GF2: ky vong co hoi", round(float(_K45[(_K45.vai == "doi_chung") & (_K45.du == "True")].p.astype(float).sum()), 2), 43.45)
check("GF1 (mo ta): bo gen co o sai khop lang gieng", int(((_K45.vai == "co_o_sai") & (_K45.khop_lang_gieng == "True")).sum()), 1)
