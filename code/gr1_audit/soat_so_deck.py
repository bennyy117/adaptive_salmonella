"""Dem thu sau: soat moi con so tren deck 57 toi 64 so voi tep goc (console va CSV), bang may.

  python code/gr1_audit/soat_so_deck.py > results/gr1_audit_20261208/soat_so_deck_console.txt

Day la tu soat (cung tac gia), khong thay duoc kiem toan doc lap. Nguon chi gom tep MAY sinh ra
(part_*_console.txt, *.csv, console cua kiem toan); KHONG gom SUMMARY_VI.md hay DEM, vi mot con so sai
chep sang ca SUMMARY lan deck se tu "khop" voi chinh no.

Moi con so tren slide duoc tim trong nguon theo gia tri, chap nhan lam tron theo so chu so thap phan
cua slide, va chap nhan dang phan tram (89.5 phan tram = 0.895). So nguyen nho hon 30 va nam 2000 toi
2030 bi bo qua vi xuat hien o khap noi. Cac so khong tim thay duoc in ra de em xem tay.
"""
import ast
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.stdout.reconfigure(encoding="utf-8")

DECKS = {"57": "code/gr1_catalog/build_deck57_{}.py", "58": "code/gr1_era/build_deck58_{}.py",
         "60": "code/gr1_era/build_deck60_{}.py", "61": "code/gr1_era/build_deck61_{}.py",
         "62": "code/gr1_era/build_deck62_{}.py", "63": "code/gr1_era/build_deck63_{}.py",
         "64": "code/gr1_era/build_deck64_{}.py",
         "65": "code/gr1_era/build_deck65_{}.py",
         "66": "code/gr1_era/build_deck66_{}.py",
         "67": "code/gr1_era/build_deck67_{}.py",
         "68": "code/gr1_era/build_deck68_{}.py",
         "69": "code/gr1_era/build_deck69_{}.py",
         "70": "code/gr1_era/build_deck70_{}.py",
         "71": "code/gr1_era/build_deck71_{}.py",
         "72": "code/gr1_era/build_deck72_{}.py",
         "73": "code/gr1_era/build_deck73_{}.py",
         "74": "code/gr1_era/build_deck74_{}.py",
         "75": "code/gr1_era/build_deck75_{}.py",
         "76": "code/gr1_era/build_deck76_{}.py",
         "77": "code/gr1_era/build_deck77_{}.py",
         "78": "code/gr1_era/build_deck78_{}.py",
         "dc20": "code/gr1_era/dinh_chinh_20_{}.py",
         "dc20b": "code/gr1_era/dinh_chinh_20b_{}.py",
         "79": "code/gr1_era/build_deck79_{}.py",
         "80": "code/gr1_era/build_deck80_{}.py",
         "81": "code/gr1_era/build_deck81_{}.py",
         "82": "code/gr1_era/build_deck82_{}.py",
         "83": "code/gr1_era/build_deck83_{}.py",
         "84": "code/gr1_era/build_deck84_{}.py",
         "85": "code/gr1_era/build_deck85_{}.py",
         "86": "code/gr1_era/build_deck86_{}.py",
         "87": "code/gr1_era/build_deck87_{}.py",
         "88": "code/gr1_era/build_deck88_{}.py",
         "89": "code/gr1_era/build_deck89_{}.py",
         "90": "code/gr1_era/build_deck90_{}.py",
         "91": "code/gr1_era/build_deck91_{}.py",
         "92": "code/gr1_era/build_deck92_{}.py",
         "93": "code/gr1_era/build_deck93_{}.py",
         "94": "code/gr1_era/build_deck94_{}.py",
         "95": "code/gr1_era/build_deck95_{}.py",
         "96": "code/gr1_era/build_deck96_{}.py",
         "97": "code/gr1_era/build_deck97_{}.py",
         "98": "code/gr1_era/build_deck98_{}.py",
         "99": "code/gr1_era/build_deck99_{}.py", "100": "code/gr1_era/build_deck100_{}.py", "101": "code/gr1_era/build_deck101_{}.py", "102": "code/gr1_era/build_deck102_{}.py", "103": "code/gr1_era/build_deck103_{}.py", "104": "code/gr1_era/build_deck104_{}.py", "105": "code/gr1_era/build_deck105_{}.py", "106": "code/gr1_era/build_deck106_{}.py", "107": "code/gr1_era/build_deck107_{}.py", "108": "code/gr1_era/build_deck108_{}.py", "109": "code/gr1_era/build_deck109_{}.py", "110": "code/gr1_era/build_deck110_{}.py", "111": "code/gr1_era/build_deck111_{}.py", "112": "code/gr1_era/build_deck112_{}.py"}
SRC_DIRS = ["results/gr1_catalog_20261208", "results/gr1_era_20261208", "results/gr1_residual_20261206",
            "results/gr1_transfer_20261207", "results/gr1_audit_20261208", "results/gr1_reads_20261129",
            "results/gr1_evidence_20261129", "results/gr1_scaling_labmic_20261206", "results/gr1_gcn"]

# ------------------------------------------------------------------ nguon, rieng cho tung deck
# Ban dau dung mot nguon chung (267 nghin gia tri, ca bang xac suat lon): moi so deu "khop" nho tinh co,
# nen phep soat vo nghia. Ban nay chi cho moi deck so voi console va CSV nho cua chinh cac dot no trinh bay.
CAT_, ERA_, AUD_ = ROOT / "results/gr1_catalog_20261208", ROOT / "results/gr1_era_20261208", ROOT / "results/gr1_audit_20261208"
ERA9_ = ROOT / "results/gr1_era_20261209"
ERA10_ = ROOT / "results/gr1_era_20261210"
ERA11_ = ROOT / "results/gr1_era_20261211"
ERA12_ = ROOT / "results/gr1_era_20261212"
ERA13_ = ROOT / "results/gr1_era_20261213"
ERA14_ = ROOT / "results/gr1_era_20261214"
ERA15_ = ROOT / "results/gr1_era_20261215"
ERA16_ = ROOT / "results/gr1_era_20261216"
ERA17_ = ROOT / "results/gr1_era_20261217"
ERA18_ = ROOT / "results/gr1_era_20261218"
ERA19_ = ROOT / "results/gr1_era_20261219"
ERA20_ = ROOT / "results/gr1_era_20261220"
DT22_ = ROOT / "results/doc_tho_20261222"
BT_ = ROOT / "results/ban_thao_q1"
E23_ = ROOT / "results/gr1_era_20261223"
E24_ = ROOT / "results/doc_tho_20261224"
E25_ = ROOT / "results/doc_tho_20261225"
E26_ = ROOT / "results/doc_tho_20261226"
E27_ = ROOT / "results/dong_20261227"
E28_ = ROOT / "results/lech_ban_ghi_20261228"
E29_ = ROOT / "results/lech_mot_20261229"
E30_ = ROOT / "results/xoay_20261230"
E31_ = ROOT / "results/quet_du_an_20261231"
E32_ = ROOT / "results/trao_20270101"
E34_ = ROOT / "results/quet_csdl_20270103"
E35_ = ROOT / "results/kiem_ung_vien_20270104"
NGUON = {
    "57": [CAT_ / f"part_{x}_console.txt" for x in ("j", "k", "l", "m", "n", "o", "o5", "v")] + [CAT_ / "j_audit_all_pairs.csv"],
    "58": [ERA_ / f"part_{x}_console.txt" for x in ("p", "p6", "r", "s", "t", "t2", "u")],
    "60": [ERA_ / f"part_{x}_console.txt" for x in ("w", "w4", "x", "y", "z", "aa", "q")] + [CAT_ / "part_ab_console.txt"],
    "61": [ERA_ / f"part_{x}_console.txt" for x in ("ac", "ad", "ad2", "af", "ag")] + [CAT_ / "part_ae_console.txt"],
    "62": [CAT_ / f"part_{x}_console.txt" for x in ("ah", "ah2", "ah3", "ah4", "ah5", "ah6")]
          + [ERA_ / "part_ai_console.txt", ERA_ / "part_aj_console.txt"],
    "63": [CAT_ / f"part_{x}_console.txt" for x in ("ak", "ak2", "al", "al2")] + [CAT_ / "al_loso.csv"],
    "64": [CAT_ / f"part_{x}_console.txt" for x in ("am", "an", "ao")] + [ERA_ / "part_ap_console.txt", ERA_ / "part_aq_console.txt"]
          + [AUD_ / "xac_minh_dem5_console.txt", AUD_ / "xac_minh_ag_oceania_console.txt"],
    "65": [CAT_ / f"part_{x}_console.txt" for x in ("ar", "as", "as2", "at", "au", "ak2")] + [AUD_ / "soat_so_deck_console.txt"],
    "66": [CAT_ / f"part_{x}_console.txt" for x in ("av", "aw", "ax")] + [CAT_ / "av_bang_allele.csv"],
    "67": [CAT_ / f"part_{x}_console.txt" for x in ("az", "ba")] + [ERA_ / "part_ay_console.txt", CAT_ / "ba_bo_gen.csv", CAT_ / "hoi_lab_ngoai_cohort.csv"],
    "68": [CAT_ / f"part_{x}_console.txt" for x in ("bc", "bd", "ba", "ar")] + [ERA_ / "part_bb_console.txt"],
    "69": [CAT_ / f"part_{x}_console.txt" for x in ("be", "bf")] + [ERA_ / "part_bg_console.txt", ERA_ / "part_bb_console.txt"],
    "70": [CAT_ / f"part_{x}_console.txt" for x in ("bh", "bi", "bj", "ba", "bf")] + [CAT_ / "bi_52_o.csv"],
    "71": [ERA_ / "part_bk_console.txt", ERA_ / "part_bm_console.txt", CAT_ / "part_bl_console.txt"],
    "72": [ERA_ / "part_bn_console.txt", ERA_ / "part_bk_console.txt", CAT_ / "part_bo_console.txt", CAT_ / "part_bp_console.txt"],
    "73": sorted(AUD_.glob("thr_yab_*_console.txt")) + [AUD_ / "xac_minh_bq_console.txt", ERA_ / "part_br_console.txt",
          ERA_ / "part_bs_console.txt", ERA_ / "br_sau_o.csv", ERA_ / "bs_sau_o.csv", ERA_ / "bs_khong_nhan.csv"],
    "74": [ERA_ / "part_bt_console.txt", ERA_ / "part_bu_console.txt", ERA_ / "part_bv_console.txt",
           ERA_ / "bt_ba_khong_gian.csv", ERA_ / "bt_he_so_ho.csv", ERA_ / "bu_goc_lan.csv", ERA_ / "bv_ngan_sach_luat.csv",
           ERA_ / "gcn_era_console.txt"],
    "75": [ERA_ / "part_bw_console.txt", CAT_ / "part_bx_console.txt", ERA_ / "part_by_console.txt",
           ERA_ / "bw_nguon_thu_tu.csv", CAT_ / "bx_theo_serovar.csv", ERA_ / "by_chuong_bao.csv",
           CAT_ / "bx_bao_nham_4_2_7.csv", CAT_ / "part_bj_console.txt"],
    "76": [ERA_ / "part_bz_console.txt", ERA_ / "part_ca_console.txt", CAT_ / "part_cb_console.txt",
           ERA_ / "bz_trong_dong.csv", ERA_ / "ca_goc_lan_ho_gene.csv", CAT_ / "cb_chuong_serovar.csv"],
    "77": [CAT_ / "part_cc_console.txt", ERA_ / "part_cd_console.txt", CAT_ / "part_ce_console.txt",
           CAT_ / "cc_nhan_bai_bao.csv", ERA_ / "cd_gcn_vuot_thoi_ky.csv", CAT_ / "ce_streptomycin.csv"],
    "78": [CAT_ / "part_cg_console.txt", ERA_ / "part_ch_console.txt", CAT_ / "part_ci_console.txt",
           CAT_ / "cg_theo_thuoc.csv", ERA_ / "ch_trong_dong.csv", CAT_ / "ci_trung_gian_ngoai.csv", ERA_ / "part_bz_console.txt"],
    # dem thu hai muoi: slide dinh chinh GCN cho deck 74 toi 78, so voi tep may cua thi nghiem thang 11 va cac dot GCN
    "dc20": [ROOT / "results/gr1_gcn/readout_20261114/collapse_measurements.json", ROOT / "results/gr1_gcn/readout_20261114/test_evaluation.csv",
             ERA_ / "part_cn_console.txt", ERA_ / "part_bz_console.txt", ERA_ / "part_cd_console.txt", ERA_ / "part_bv_console.txt",
             ERA_ / "part_bw_console.txt"],
    "dc20b": [ROOT / "results/gr1_newgap_20261206/console.txt", ROOT / "results/gr1_newgap_20261206/console2.txt",
              ROOT / "results/gr1_newgap_20261206/str_breakpoint.csv"],
    "79": [ERA_ / f"part_{x}_console.txt" for x in ("cf_cl", "cn", "co", "cq", "cr", "cs", "cu", "ck")]
          + [CAT_ / "part_cj_console.txt", ERA_ / "ck_theo_nam.csv", ERA_ / "ck_co_mau.csv", ERA_ / "ck_lam_sau_fisher.csv",
             ERA_ / "cr_hoi_quy.csv", ERA_ / "cu_bootstrap.csv", ERA_ / "cn_ban_chuan_hoa.csv",
             ROOT / "results/gr1_gcn/readout_20261114/collapse_measurements.json", ROOT / "results/gr1_gcn/readout_20261114/test_evaluation.csv",
             ROOT / "results/gr1_newgap_20261206/console.txt", ROOT / "results/gr1_newgap_20261206/console4.txt",
             AUD_ / "hieu_chinh_console.txt", ERA_ / "part_cw_console.txt", ERA_ / "ck_lam_sau_co_hoan_lai.csv"],
    "80": [ERA_ / f"part_{x}_console.txt" for x in ("cm", "ct", "cp", "cv")] + [ERA_ / "cm_lau_hon.csv", ERA_ / "ct_hoi_quy_lau_hon.csv",
                                                                      ERA_ / "cp_hai_hat.csv", ERA_ / "cv_bo_nut.csv", AUD_ / "hieu_chinh_console.txt", ERA_ / "part_cv_dong_mang_console.txt"],
    # deck tong ket: so voi console cua moi dot, cong console hieu chinh; rong hon cac deck khac nen de trung tinh co hon
    "81": sorted(ERA_.glob("part_*_console.txt")) + sorted(CAT_.glob("part_*_console.txt"))
          + sorted(ERA9_.glob("part_*_console.txt")) + [AUD_ / "hieu_chinh_console.txt"],
    "82": sorted(ERA9_.glob("part_*_console.txt")) + sorted(ERA9_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "83": sorted(ERA10_.glob("part_*_console.txt")) + sorted(ERA10_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "84": sorted(ERA11_.glob("part_*_console.txt")) + sorted(ERA11_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "85": sorted(ERA12_.glob("part_*_console.txt")) + sorted(ERA12_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "86": sorted(ERA13_.glob("part_*_console.txt")) + sorted(ERA13_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "87": sorted(ERA14_.glob("part_*_console.txt")) + sorted(ERA14_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "88": sorted(ERA15_.glob("part_*_console.txt")) + sorted(ERA15_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "89": sorted(ERA16_.glob("part_*_console.txt")) + sorted(ERA16_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "90": sorted(ERA17_.glob("part_*_console.txt")) + sorted(ERA17_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "91": sorted(ERA18_.glob("part_*_console.txt")) + sorted(ERA18_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "92": sorted(ERA19_.glob("part_*_console.txt")) + sorted(ERA19_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "93": sorted(ERA20_.glob("part_*_console.txt")) + sorted(ERA20_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt"],
    "94": sorted(DT22_.glob("*_console.txt")) + sorted(DT22_.glob("*.csv")) + [BT_ / "mo_hinh_nhieu_console.txt", AUD_ / "hieu_chinh_console.txt"],
    "95": sorted(E23_.glob("*_console.txt")) + sorted(E23_.glob("*.csv")) + [ROOT / "results/gr1_residual_20261206/part_a_console.txt", AUD_ / "hieu_chinh_console.txt"],
    "96": sorted(E24_.glob("*_console.txt")) + sorted(E24_.glob("*.csv")) + [BT_ / "hinh_4_data.csv", BT_ / "bang_1_console.txt", ROOT / "results/gr1_era_20261210/part_dm_console.txt", ROOT / "results/gr1_residual_20261206/part_a_console.txt", AUD_ / "hieu_chinh_console.txt"],
    "97": sorted(E25_.glob("*_console.txt")) + sorted(E25_.glob("*.csv")) + [E24_ / "part_fo_console.txt", E24_ / "part_fo_hau_nghiem_console.txt", AUD_ / "hieu_chinh_console.txt"],
    "98": sorted(E26_.glob("*_console.txt")) + sorted(E26_.glob("*.csv")) + sorted(E27_.glob("*_console.txt")) + sorted(E27_.glob("*.csv")) + [ROOT / "results/gr1_catalog_20261208/bd_cap_dung_canh.csv", AUD_ / "hieu_chinh_console.txt"],
    "99": sorted(E28_.glob("*_console.txt")) + sorted(E28_.glob("*.csv")) + [AUD_ / "hieu_chinh_console.txt", ROOT / "results/DEM_20261208_VI.md"],  # tong dem 40 nam o nhat ky
    "100": sorted(E29_.glob("*_console.txt")) + sorted(E29_.glob("*.csv")) + [E29_ / "fw_ena_prjna292661.tsv", E28_ / "part_fu_lo_console.txt", E28_ / "fu_da_so.csv", AUD_ / "hieu_chinh_console.txt", ROOT / "results/DEM_20261208_VI.md"],
    "103": sorted(E34_.glob("*_console.txt")) + sorted(E35_.glob("*_console.txt")) + [E34_ / "SUMMARY_VI.md", E35_ / "SUMMARY_VI.md", ROOT / "results/z_lang_gieng_20270105/part_gi_console.txt", ROOT / "results/z_lang_gieng_20270105/part_gi_doi_chung_console.txt", ROOT / "results/z_lang_gieng_20270105/SUMMARY_VI.md", ROOT / "results/doi_tac_20270106/part_gj_console.txt", ROOT / "results/doi_tac_20270106/SUMMARY_VI.md", ROOT / "results/cap_noi_bo_20270107/part_gk_console.txt", ROOT / "results/cap_noi_bo_20270107/SUMMARY_VI.md", ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "104": [ROOT / "results/csdl_sai_goi_20270108/gl_lay_log.txt", ROOT / "results/csdl_sai_goi_20270108/part_gl_hau_nghiem2_console.txt", ROOT / "results/csdl_sai_goi_20270108/part_gl_console.txt", ROOT / "results/csdl_sai_goi_20270108/part_gl_hau_nghiem_console.txt",
             ROOT / "results/csdl_sai_goi_20270108/SUMMARY_VI.md", ROOT / "results/kiem_gene_nhanh/kiem_console.txt",
             ROOT / "results/theo_nam_20270109/part_gm_console.txt", ROOT / "results/theo_nam_20270109/part_gm_hau_nghiem_console.txt",
             ROOT / "results/theo_nam_20270109/part_gm_hau_nghiem2_console.txt", ROOT / "results/theo_nam_20270109/SUMMARY_VI.md",
             ROOT / "results/doi_chieu_gene_20270110/part_gn_console.txt", ROOT / "results/doi_chieu_gene_20270110/part_gn_hau_nghiem_console.txt",
             ROOT / "results/doi_chieu_gene_20270110/part_gn_hau_nghiem2_console.txt", ROOT / "results/doi_chieu_gene_20270110/SUMMARY_VI.md",
             ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "105": [ROOT / "results/lang_gieng_csdl_20270111/part_go_console.txt", ROOT / "results/lang_gieng_csdl_20270111/part_go_hau_nghiem_console.txt",
             ROOT / "results/lang_gieng_csdl_20270111/SUMMARY_VI.md", ROOT / "results/du_an_moi_20270112/part_gp_console.txt",
             ROOT / "results/du_an_moi_20270112/part_gp_hau_nghiem_console.txt", ROOT / "results/du_an_moi_20270112/SUMMARY_VI.md",
             ROOT / "results/csdl_sai_goi_20270108/part_gl_hau_nghiem2_console.txt", ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "106": [ROOT / "results/ung_vien_moi_20270113/verify_console.txt", ROOT / "results/ung_vien_moi_20270113/part_gq_console.txt", ROOT / "results/ung_vien_moi_20270113/part_gq_hau_nghiem_console.txt",
             ROOT / "results/ung_vien_moi_20270113/part_hop_gan_chat_luong_console.txt", ROOT / "results/ung_vien_moi_20270113/SUMMARY_VI.md",
             ROOT / "results/lap_lai_du_an_20270114/part_gr_console.txt", ROOT / "results/lap_lai_du_an_20270114/SUMMARY_VI.md",
             ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "107": [ROOT / "results/co_che_khac_20270115/part_gs_console.txt", ROOT / "results/co_che_khac_20270115/part_gs_hau_nghiem_console.txt",
             ROOT / "results/co_che_khac_20270115/SUMMARY_VI.md", ROOT / "results/co_them_gi_20270116/part_gt_console.txt",
             ROOT / "results/co_them_gi_20270116/part_gt_hau_nghiem_console.txt", ROOT / "results/co_them_gi_20270116/verify_console.txt",
             ROOT / "results/csdl_sai_goi_20270108/part_gl_console.txt", ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "108": [ROOT / "results/trong_du_an_20270118/part_gv_console.txt", ROOT / "results/trong_du_an_20270118/SUMMARY_VI.md",
             ROOT / "results/theo_vung_20270120/part_gx_console.txt", ROOT / "results/theo_vung_20270120/SUMMARY_VI.md",
             ROOT / "results/theo_vung_20270120/verify_console.txt", ROOT / "results/csdl_sai_goi_20270108/part_gl_console.txt",
             ROOT / "results/ban_thao_q1/SOAT_LAN_11_VI.md", ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "112": [ROOT / "results/ban_thao_q1/BAN_THAO_GON_EN.md", ROOT / "results/SO_CAI_KET_LUAN_VI.md",
             ROOT / "results/lech_ban_ghi_20261228/part_fu_fv_console.txt",
             ROOT / "results/nhiem_sac_the_20270119/part_gw_console.txt", ROOT / "results/nhiem_sac_the_20270119/part_gw_hau_nghiem_console.txt",
             ROOT / "results/nhiem_sac_the_20270119/verify_console.txt",
             ROOT / "results/DEM_20261208_VI.md", ROOT / "results/TONG_KET_DEM_60_64_VI.md",
             ROOT / "results/protein_doc_tho_20270117/part_gu_hau_nghiem_console.txt",
             ROOT / "results/protein_doc_tho_20270117/verify_console.txt",
             ROOT / "results/theo_vung_20270120/part_gx_console.txt", ROOT / "results/trong_du_an_20270118/part_gv_console.txt",
             ROOT / "results/khoang_tin_20270121/gy_khoang_phan_tram.csv",
             ROOT / "results/dong_cua_16_20270122/part_ha_hau_nghiem_console.txt", AUD_ / "hieu_chinh_console.txt"],
    "111": [ROOT / "results/protein_doc_tho_20270117/part_gu_console.txt",
             ROOT / "results/protein_doc_tho_20270117/part_gu_hau_nghiem_console.txt",
             ROOT / "results/protein_doc_tho_20270117/SUMMARY_VI.md", ROOT / "results/protein_doc_tho_20270117/verify_console.txt",
             ROOT / "results/protein_doc_tho_20270117/gu_do_nhay_console.txt",
             ROOT / "results/protein_doc_tho_20270117/PREREGISTRATION_GU.md",
             ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "110": [ROOT / "results/dong_cua_16_20270122/part_ha_hau_nghiem_console.txt",
             ROOT / "results/dong_cua_16_20270122/SUMMARY_VI.md", ROOT / "results/dong_cua_16_20270122/verify_console.txt",
             ROOT / "results/dong_cua_16_20270122/ha_cum_theo_thoi_ky.csv", ROOT / "results/theo_vung_20270120/part_gx_console.txt",
             ROOT / "results/gr1_catalog_20261208/part_ah2_console.txt",
             ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "109": [ROOT / "results/khoang_tin_20270121/part_gy_console.txt", ROOT / "results/khoang_tin_20270121/SUMMARY_VI.md",
             ROOT / "results/khoang_tin_20270121/verify_console.txt", ROOT / "results/khoang_tin_20270121/gy_khoang.csv", ROOT / "results/khoang_tin_20270121/gy_khoang_phan_tram.csv",
             ROOT / "results/csdl_sai_goi_20270108/part_gl_hau_nghiem2_console.txt", ROOT / "results/trong_du_an_20270118/part_gv_console.txt",
             ROOT / "results/ban_thao_q1/SOAT_LAN_11_VI.md", ROOT / "results/ban_thao_q1/SOAT_LAN_12_VI.md",
             ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "102": sorted(E31_.glob("*_console.txt")) + sorted(E32_.glob("*_console.txt")) + [E30_ / "part_gc_console.txt", E31_ / "SUMMARY_VI.md", E32_ / "SUMMARY_VI.md", ROOT / "results/lang_gieng_kh_20270102/part_gf_console.txt", ROOT / "results/lang_gieng_kh_20270102/SUMMARY_VI.md", ROOT / "results/DEM_20261208_VI.md", AUD_ / "hieu_chinh_console.txt"],
    "101": sorted(E30_.glob("*_console.txt")) + sorted(E30_.glob("*.csv")) + [E30_ / "gc_bvbrc_amr.csv", E30_ / "gb_log.txt", AUD_ / "hieu_chinh_console.txt", ROOT / "results/DEM_20261208_VI.md"]
          + [AUD_ / "hieu_chinh_console.txt", ERA_ / "cu_bootstrap.csv", ERA_ / "ck_co_mau.csv", ERA_ / "ck_lam_sau_fisher.csv",
             ROOT / "results/gr1_gcn/readout_20261114/test_evaluation.csv", ROOT / "results/gr1_gcn/readout_20261114/collapse_measurements.json"],
}
# dem thu muoi bon: slide dinh chinh moi (dinh_chinh_14) cua deck 60, 61, 72 chi so voi nguon cua deck 73,
# cac slide cu cua ba deck ay van chi so voi nguon cu cua chung
# slide dinh chinh (dinh_chinh) cua deck cu so voi nguon cua deck 64 va console kiem toan
KT = sorted(AUD_.glob("*_console.txt"))
NUM_SRC = re.compile(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?%?")


def doc_nguon(files):
    vs = set()
    for p in files:
        if not p.exists():
            print("  thieu nguon:", p.name)
            continue
        for m in NUM_SRC.finditer(p.read_text(encoding="utf-8", errors="ignore")):
            tk = m.group(0); pct = tk.endswith("%")
            try:
                v = float(tk.rstrip("%"))
            except ValueError:
                continue
            vs.add(round(v / 100 if pct else v, 9)); vs.add(round(v, 9))
    return sorted(vs)


SRC = {d: doc_nguon(f) for d, f in NGUON.items()}
SRC_DC = doc_nguon(NGUON["64"] + KT)
for d, v in SRC.items():
    print(f"nguon deck {d}: {len(v)} gia tri")


def found(x, dec, vals_sorted, pct=False):
    """Ban siet: chi doi sang dang ti le (x / 100) khi chu 'percent' hay 'phan tram' dung ngay sau so."""
    import bisect
    tol = 0.5 * 10 ** (-dec) + 1e-9
    for target in ({x, x / 100} if pct else {x}):
        for tg in (target, -target):
            i = bisect.bisect_left(vals_sorted, tg - tol)
            if i < len(vals_sorted) and vals_sorted[i] <= tg + tol:
                return True
    return False


# ------------------------------------------------------------------ chu tren slide
def strings(path):
    tree = ast.parse(Path(path).read_text(encoding="utf-8"))
    doc = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef)) and node.body and isinstance(node.body[0], ast.Expr) \
                and isinstance(getattr(node.body[0], "value", None), ast.Constant):
            doc.add(id(node.body[0].value))
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef):
            for sub in ast.walk(node):
                if isinstance(sub, ast.Constant) and isinstance(sub.value, str) and id(sub) not in doc:
                    out.append((node.name, sub.value))
    return out


NUM_EN = re.compile(r"(?<![\w.,])\d{1,3}(?:,\d{3})+(?:\.\d+)?|(?<![\w.,])\d+(?:\.\d+)?")
NUM_VI = re.compile(r"(?<![\w.,])\d{1,3}(?:\.\d{3})+(?:,\d+)?|(?<![\w.,])\d+(?:,\d+)?")
SKIP_FN = {"build"}
tong = khong = 0
rows = []
for deck, pat in DECKS.items():
    for lang in ("en", "vi"):
        path = ROOT / pat.format(lang)
        if not path.exists():
            continue
        for fn, sv in strings(path):
            if fn in SKIP_FN or sv.startswith(("slides/", "code/", "results/")):
                continue
            for m in (NUM_EN if lang == "en" else NUM_VI).finditer(sv):
                t = m.group(0)
                if lang == "en":
                    norm = t.replace(",", "")
                else:
                    norm = t.replace(".", "").replace(",", ".")
                try:
                    x = float(norm)
                except ValueError:
                    continue
                dec = len(norm.split(".")[1]) if "." in norm else 0
                if dec == 0 and (x < 30 or 2000 <= x <= 2030):
                    continue
                tong += 1
                src_ = SRC_DC if fn == "dinh_chinh" else (SRC["73"] if fn == "dinh_chinh_14" else (SRC["75"] if fn in ("dinh_chinh_16", "dinh_chinh_17") else SRC[deck]))
                pct = bool(re.match(r"\s*(percent|phần trăm)", sv[m.end():m.end() + 12]))
                if not found(x, dec, src_, pct):
                    khong += 1
                    a, b = max(0, m.start() - 50), min(len(sv), m.end() + 40)
                    rows.append((deck, lang, fn, t, sv[a:b].replace("\n", " ")))
print(f"so con so duoc soat: {tong} | khong tim thay trong nguon: {khong}\n")
for deck, lang, fn, t, ctx in rows:
    print(f"deck {deck} {lang} | {fn:<14} | {t:<10} | ...{ctx}...")

# ------------------------------------------------------------------ do nhay cua chinh phep soat
# Mot so "tim thay" co the chi la trung tinh co voi mot gia tri khong lien quan. Uoc luong: lam lech moi
# so tren slide nhu mot loi danh may (cong hoac tru 3 toi 30 don vi o chu so cuoi), roi xem phep soat
# con "tim thay" bao nhieu phan. Phan con lai la phan loi danh may ma phep soat bat duoc.
import random
random.seed(20261210)
trung = tong_l = 0
theo_dec = {}
for deck, pat in DECKS.items():
    path = ROOT / pat.format("en")
    if not path.exists():
        continue
    for fn, sv in strings(path):
        if fn in SKIP_FN:
            continue
        for m in NUM_EN.finditer(sv):
            norm = m.group(0).replace(",", "")
            x = float(norm); dec = len(norm.split(".")[1]) if "." in norm else 0
            if dec == 0 and (x < 30 or 2000 <= x <= 2030):
                continue
            step = 10 ** (-dec) * random.choice([-1, 1]) * random.randint(3, 30)
            y = round(x + step, dec)
            if y <= 0:
                continue
            src_ = SRC_DC if fn == "dinh_chinh" else SRC[deck]
            pct = bool(re.match(r"\s*(percent|phần trăm)", sv[m.end():m.end() + 12]))
            hit = found(y, dec, src_, pct)
            trung += hit; tong_l += 1
            a, b = theo_dec.get(dec, (0, 0)); theo_dec[dec] = (a + hit, b + 1)
print(f"\ndo nhay: lam lech {tong_l} so (ban tieng Anh); van 'tim thay' {trung} = {trung / tong_l:.3f}, "
      f"tuc phep soat bat duoc chung {1 - trung / tong_l:.3f} loi danh may")
for dec, (a, b) in sorted(theo_dec.items()):
    print(f"  {dec} chu so thap phan: {b} so, trung tinh co {a / b:.3f}")
