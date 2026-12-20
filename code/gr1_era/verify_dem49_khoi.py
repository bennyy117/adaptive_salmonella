
# Khoi tinh lai doc lap cho dem 49 (dot GJ): dem lai so lang gieng du du lieu va so bo gen Z co ben kia bang luat viet lai.
print("=" * 25, "dem thu bon muoi chin: ben kia cua cap doi bo gen trong vong nam luot (GJ)")
E37 = ROOT / "results/doi_tac_20270106"
_K49 = pd.read_csv(E37 / "gj_ket_qua_z.csv", dtype=str)
check("GJ: so bo gen Z co ben kia", int((_K49.ben_kia.astype(int) > 0).sum()), 1)
check("GJ: bo gen Z co ben kia", _K49[_K49.ben_kia.astype(int) > 0].bo_gen_z.tolist(), ["590.15276"])
check("GJ: tong lang gieng du du lieu", int(_K49.lang_gieng_du.astype(int).sum()), 52)
