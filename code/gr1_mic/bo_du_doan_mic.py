import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chay_hi as _I
import chay_ho as _O
import conformal_trong_so as _W
import mo_hinh_thu_tu as _TT
import mo_hinh_thu_tu_w as _TW


# 0 do chinh xac, 1 kiem duyet trai (<=), 2 kiem duyet phai (>)
def _kieu(sign):
    sign = np.asarray(sign, dtype=object)
    return np.where(np.isin(sign, ["<=", "<"]), 1,
                    np.where(np.isin(sign, [">", ">="]), 2, 0))


class BoDuDoanMIC:

    # khởi tạo tham số và trạng thái ban đầu của đối tượng
    def __init__(self, alpha=0.10, lam=1.0, can_bang=True, cheo_dong=True, trong_so=True,
                 toi_thieu_dong=10):
        self.alpha = float(alpha)
        self.lam = float(lam)
        self.can_bang = bool(can_bang)
        self.cheo_dong = bool(cheo_dong)
        self.trong_so = bool(trong_so)
        self.toi_thieu_dong = int(toi_thieu_dong)


    # huấn luyện mô hình trên tập dữ liệu đầu vào
    def fit(self, X, t, sign, dong, khang=None):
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

        # thực hiện xử lý cho hàm khop
        def _khop(ii):
            if self.da_can_bang:
                return _TW.fit_w(X[ii], j[ii], kind[ii], self.K_, lam=self.lam,
                                 w=_TW.trong_so_can_bang(np.asarray(khang)[ii]))
            return _TT.fit(X[ii], j[ii], kind[ii], self.K_, lam=self.lam)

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
        if not diem2:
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


    # thực hiện xử lý cho hàm xac suat
    def _xac_suat(self, X):
        _, _, P = _TT.predict_grid(self.theta_, self.beta_, np.asarray(X, dtype=float), self.muc_)
        return P

    # thực hiện xử lý cho hàm nguong
    def _nguong(self, X, diem):
        if not self.trong_so:
            return np.full(len(X), _O.nguong(diem))
        wc, wt = _W.ti_so_mat_do(self.X_hc_, np.asarray(X, dtype=float))
        return np.array([_W.nguong_co_trong_so(diem, wc, wt[i], self.alpha)
                         for i in range(len(X))])

    # thực hiện xử lý cho hàm tap du doan
    def tap_du_doan(self, X):
        P = self._xac_suat(X)
        q = self._nguong(X, self.diem2_)
        return P >= (1.0 - q[:, None])

    # tìm mức mic cận trên an toàn từ phân phối xác suất và ngưỡng conformal
    def can_tren(self, X):
        P = self._xac_suat(X)
        q = self._nguong(X, self.diem1_)
        return np.array([_O.can_tren(P[i:i + 1], q[i])[0] for i in range(len(P))], dtype=int)

    # true khi can tren nam tai hoac duoi nguong nhay cua clsi, tinh bang mg/l
    def goi_chac_nhay(self, X, s_toi_da):
        return self.muc_[self.can_tren(X)] <= np.log2(float(s_toi_da))
