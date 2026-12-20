"""Ban cai dat tham chieu cua phuong phap duoc khuyen nghi trong ban thao thu hai.

Gom lai thanh MOT giao dien cho nguoi khac dung lai. Ba manh, moi manh do duoc o mot dot rieng:

  1. Mo hinh thu tu co kiem duyet, hop ly nhan TRONG SO CAN BANG LOP        (dot HS)
  2. Hieu chuan conformal GOP DIEM LECH CHEO DONG                            (dot HK)
  3. Hieu chuan lai bang TI SO HOP LY uoc luong ngoai gap                    (dot HT)

Manh 1 chua cho hong theo LOP (ti le ca khang bi goi la nhay: 0,323 xuong 0,039).
Manh 2 va 3 chua cho hong theo DONG (do phu 0,864 len 0,922, 9 tren 10 thuoc dung muc danh nghia).
Dot HY do rieng tung manh va cho thay chung bu nhau chu khong thay nhau.

Vi du dung:

    from bo_du_doan_mic import BoDuDoanMIC
    bo = BoDuDoanMIC(alpha=0.10).fit(X_tr, t_tr, sign_tr, dong_tr, khang_tr)
    tap = bo.tap_du_doan(X_te)          # ma tran bool n x K, tap muc pha loang
    can = bo.can_tren(X_te)             # chi so muc, can tren mot phia
    nhay = bo.goi_chac_nhay(X_te, smax) # bool, co dam goi la nhay khong

Moi con so trong tai lieu nay truy duoc ve mot tep trong results/ va da duoc verify.py tinh lai.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chay_hi as _I                                    # noqa: E402
import chay_ho as _O                                    # noqa: E402
import conformal_trong_so as _W                         # noqa: E402
import mo_hinh_thu_tu as _TT                            # noqa: E402
import mo_hinh_thu_tu_w as _TW                          # noqa: E402


def _kieu(sign):
    """0 do chinh xac, 1 kiem duyet trai (<=), 2 kiem duyet phai (>)."""
    sign = np.asarray(sign, dtype=object)
    return np.where(np.isin(sign, ["<=", "<"]), 1,
                    np.where(np.isin(sign, [">", ">="]), 2, 0))


class BoDuDoanMIC:
    """Du doan MIC tren luoi pha loang, kem tap co bao dam do phu.

    Tham so
      alpha      muc khong phu cho phep; 0,10 nghia la nham toi do phu 0,90
      lam        phat L2 tren he so, khong phat chan
      can_bang   co nhan hop ly bang trong so can bang lop hay khong (manh 1)
      cheo_dong  co gop diem lech cheo dong hay khong (manh 2)
      trong_so   co hieu chuan lai bang ti so hop ly hay khong (manh 3)
      toi_thieu_dong  so bo gen toi thieu cua mot dong de no duoc dung lam tap cham diem lech
    """

    def __init__(self, alpha=0.10, lam=1.0, can_bang=True, cheo_dong=True, trong_so=True,
                 toi_thieu_dong=10):
        self.alpha = float(alpha)
        self.lam = float(lam)
        self.can_bang = bool(can_bang)
        self.cheo_dong = bool(cheo_dong)
        self.trong_so = bool(trong_so)
        self.toi_thieu_dong = int(toi_thieu_dong)

    # ---------------- khop ----------------

    def fit(self, X, t, sign, dong, khang=None):
        """X ma tran dac trung; t log2 nong do ghi; sign dau kiem duyet; dong nhan dong vi khuan.

        `khang` la nhan nhi phan khang hay nhay, chi can khi can_bang bat. Neu khong dua thi
        can_bang tu tat va bo bao lai qua thuoc tinh `.da_can_bang`.
        """
        X = np.asarray(X, dtype=float)
        t = np.asarray(t, dtype=float)
        kind = _kieu(sign)
        dong = np.asarray(dong, dtype=object)
        self.muc_ = _I.luoi(t, kind)
        self.K_ = len(self.muc_)
        j = np.searchsorted(self.muc_, t)
        cx = kind == 0
        self.da_can_bang = bool(self.can_bang and khang is not None)
        w = (_TW.trong_so_can_bang(np.asarray(khang)[np.arange(len(t))])
             if self.da_can_bang else None)

        def _khop(ii):
            if self.da_can_bang:
                return _TW.fit_w(X[ii], j[ii], kind[ii], self.K_, lam=self.lam,
                                 w=_TW.trong_so_can_bang(np.asarray(khang)[ii]))
            return _TT.fit(X[ii], j[ii], kind[ii], self.K_, lam=self.lam)

        # --- diem lech hieu chuan ---
        diem2, diem1, idx = [], [], []
        if self.cheo_dong:
            for d in sorted(set(dong)):
                ihc = np.flatnonzero((dong == d) & cx)
                ipt = np.flatnonzero(dong != d)
                if len(ihc) < self.toi_thieu_dong or len(ipt) < 80:
                    continue
                if len(np.unique(j[ipt])) < 2:
                    continue
                th, be = _khop(ipt)
                _, _, P = _TT.predict_grid(th, be, X[ihc], self.muc_)
                diem2.append(1.0 - _I.khoi_quan_sat(P, j[ihc], kind[ihc]))
                diem1.append(_O.khoi_duoi(P, j[ihc]))
                idx.append(ihc)
        if not diem2:                                    # lui ve chia doi chuan
            rng = np.random.default_rng(0)
            kho = np.flatnonzero(cx)
            k = max(40, int(0.25 * len(kho)))
            ihc = rng.choice(kho, size=k, replace=False)
            ipt = np.setdiff1d(np.arange(len(t)), ihc)
            th, be = _khop(ipt)
            _, _, P = _TT.predict_grid(th, be, X[ihc], self.muc_)
            diem2, diem1, idx = ([1.0 - _I.khoi_quan_sat(P, j[ihc], kind[ihc])],
                                 [_O.khoi_duoi(P, j[ihc])], [ihc])
            self.da_cheo_dong = False
        else:
            self.da_cheo_dong = True
        self.diem2_ = np.concatenate(diem2)
        self.diem1_ = np.concatenate(diem1)
        self.X_hc_ = X[np.concatenate(idx)]
        self.theta_, self.beta_ = _khop(np.arange(len(t)))
        return self

    # ---------------- du doan ----------------

    def _xac_suat(self, X):
        _, _, P = _TT.predict_grid(self.theta_, self.beta_, np.asarray(X, dtype=float), self.muc_)
        return P

    def _nguong(self, X, diem):
        """Tra mot nguong cho moi diem test (co trong so) hoac mot nguong chung."""
        if not self.trong_so:
            return np.full(len(X), _O.nguong(diem))
        wc, wt = _W.ti_so_mat_do(self.X_hc_, np.asarray(X, dtype=float))
        return np.array([_W.nguong_co_trong_so(diem, wc, wt[i], self.alpha)
                         for i in range(len(X))])

    def tap_du_doan(self, X):
        """Tap muc pha loang hai phia, ma tran bool n x K."""
        P = self._xac_suat(X)
        q = self._nguong(X, self.diem2_)
        return P >= (1.0 - q[:, None])

    def can_tren(self, X):
        """Can tren mot phia, tra CHI SO muc (dung self.muc_ de doi ra thang log2)."""
        P = self._xac_suat(X)
        q = self._nguong(X, self.diem1_)
        return np.array([_O.can_tren(P[i:i + 1], q[i])[0] for i in range(len(P))], dtype=int)

    def goi_chac_nhay(self, X, s_toi_da):
        """True khi can tren nam tai hoac duoi nguong nhay cua CLSI, tinh bang mg/L."""
        return self.muc_[self.can_tren(X)] <= np.log2(float(s_toi_da))
