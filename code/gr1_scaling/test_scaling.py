"""Kiem tra don vi cho luot chay 18/11.

  .venv-string/bin/python code/gr1_scaling/test_scaling.py
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cohort as CO
import canon as C
import run_scaling as RS
from summarise import holm, perm_p, p_floor

OUT = CO.OUT


def test_khoa_khong_bi_sap_thanh_float():
    """Hai bo gen khac nhau khong duoc chung mot khoa."""
    meta = CO.read_keyed(CO.SEQ / "external_meta.csv", numeric=False)
    assert "149539.349" in meta.index and "149539.3490" in meta.index
    assert not meta.index.duplicated().any()
    assert len(meta) == 2675
    sap = pd.read_csv(CO.SEQ / "external_meta.csv", index_col=0)
    assert int(sap.index.duplicated().sum()) == 13, "loi goc phai con do duoc"


def test_du_39_o_va_moi_o_du_luc():
    _, labels, serovar = CO.load("family")
    cells = CO.eligible_cells(labels, serovar, CO.PRIMARY)
    assert len(cells) == 39
    assert (cells.n_pos >= CO.MIN_POS).all() and (cells.n_neg >= CO.MIN_NEG).all()


def test_moi_thuoc_deu_co_ho_nhan_qua():
    X, _, _ = CO.load("family")
    for drug in CO.PRIMARY + CO.SECONDARY:
        fams = [f for f in C.FAM_DRUG[drug] if f in X.columns]
        assert fams, drug


def test_khong_bo_gen_nao_vua_huan_luyen_vua_kiem_thu():
    curve = pd.read_csv(OUT / "curve_family.csv")
    X, labels, serovar = CO.load("family")
    rng = np.random.default_rng(0)
    pool = serovar[serovar != "Newport"]
    ids = RS.draw(rng, pool, sorted(pool.unique()), 25)
    assert len(set(ids) & set(serovar.index[serovar == "Newport"])) == 0
    assert curve.serovar.nunique() == 8


def test_nhanh_A_giu_dung_ngan_sach_va_so_serovar():
    curve = pd.read_csv(OUT / "curve_family.csv")
    a = curve[curve.arm == "A"]
    assert (a.n_train <= RS.ARM_A_BUDGET).all()
    for K in RS.ARM_A_K:
        assert (a[a.K == K].n_donors == K).all()
    assert set(a[a.K == 1].n_train) == {RS.ARM_A_BUDGET}


def test_nhanh_B_dung_het_serovar_cho():
    curve = pd.read_csv(OUT / "curve_family.csv")
    b = curve[curve.arm == "B"]
    assert (b.n_donors == 7).all()
    assert b[b.budget == "all"].n_train.min() > 2000


def test_bay_thuoc_chinh_khong_luot_nao_bi_bo():
    """Luot bi bo chi duoc xay ra o thuoc phu.

    CIP co 84 ca khang va CA 84 nam trong Kentucky, nen giu Kentucky lai thi tap
    huan luyen khong con mot ca khang nao. Nghia la CIP khong the danh gia ngoai
    serovar trong cohort nay, va do la mot ket luan chu khong phai mot loi.
    """
    for space in ("family", "raw"):
        curve = pd.read_csv(OUT / f"curve_{space}.csv")
        primary = curve[curve.drug.isin(CO.PRIMARY)]
        assert primary.ap.notna().all(), f"{space}: thuoc chinh co luot bi bo"
        skipped = curve[curve.ap.isna()]
        assert set(skipped.drug) <= {"CIP", "NAL"}, sorted(set(skipped.drug))
        assert (skipped.n_train_pos == 0).all()


def test_holm_dung_tren_vi_du_biet_truoc():
    adj = holm(np.array([0.01, 0.04, 0.03]))
    assert np.allclose(adj, [0.03, 0.06, 0.06]), adj
    assert (holm(np.array([0.5, 0.5])) <= 1.0).all()


def test_p_cua_phep_dao_dau_khong_the_duoi_san():
    for n in (4, 6, 8):
        values = np.full(n, 0.5)
        assert perm_p(values) >= p_floor(n) - 1e-9


def test_luat_tra_catalog_khong_phu_thuoc_khong_gian_dac_trung():
    """Moc luat phai doc tu khong gian ho du mo hinh dung khong gian nao."""
    a = pd.read_csv(OUT / "reference_family.csv")
    b = pd.read_csv(OUT / "reference_raw.csv")
    key = ["drug", "serovar"]
    a = a[a.reference == "rule_catalog"].set_index(key).ap
    b = b[b.reference == "rule_catalog"].set_index(key).ap
    assert np.allclose(a.sort_index().to_numpy(), b.sort_index().to_numpy())


def test_chung_am_bang_ti_le_nen():
    ref = pd.read_csv(OUT / "reference_family.csv")
    prev = ref[ref.reference == "prevalence"]
    assert np.allclose(prev.ap, prev.n_pos / prev.n_test, atol=1e-9)


def test_hai_khong_gian_cho_cung_phan_xu():
    """Quy tac chot truoc: hai khong gian khac ket luan thi la chua chung minh."""
    v = pd.read_csv(OUT / "verdicts.csv")
    pivot = v.pivot(index="hypothesis", columns="space", values="passed")
    assert (pivot.family == pivot.raw).all()


def test_lo_hong_FIS_la_that_con_CHL_la_nhan_ban():
    frame = pd.read_csv(OUT / "label_artifact_check.csv")
    chl = frame[(frame.drug == "CHL") & (frame.serovar == "Anatum")].iloc[0]
    assert chl.sens_all < 0.1 and chl.sens_broth == 1.0
    fis = frame[frame.drug == "FIS"]
    assert fis.sens_broth.dropna().max() == 0.0


def test_loi_khoa_trung_khong_doi_con_so_da_cong_bo():
    audit = pd.read_csv(OUT / "audit_dup_ids.csv")
    assert audit.d_precision.abs().max() < 1e-9
    assert audit.d_recall.abs().max() < 1e-9


def main():
    passed = []
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            passed.append(name)
    print(f"{len(passed)} kiem tra dat")
    for name in passed:
        print("  OK", name)


if __name__ == "__main__":
    main()
