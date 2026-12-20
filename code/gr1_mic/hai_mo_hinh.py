"""Dot HAI: bieu dien HOC DUOC cho bai toan MIC thu tu co kiem duyet.

Chot truoc o results/mic_gcn_thu_tu_20270221/PREREGISTRATION_HAI.md.

Ba mo hinh hoc, cung MOT dau ra la logit tich luy co kiem duyet y het `mo_hinh_thu_tu`:

  P(bac <= j | x) = sigmoid(theta_j - eta(x))

chi khac nhau o eta(x):

  mlp   eta = w2 . tanh(W1' x + b1)                       W1 (30 x an) tu do
  gcn   eta = w2 . tanh(H' x + b1),  H = A tanh(A E Wa + ba) Wb
        E la nhung hoc duoc cua 30 ho gene, A la ma tran ke chuan hoa (co vong tu than) cua
        do thi dong xuat hien tinh CHI tren tap huan luyen cua lan khop ay. Tong tren cac ho ma bo
        gen mang (x' H) la phep gop; mlp chinh la gcn voi H tu do, nen hai mo hinh long nhau.
  xao   y het gcn nhung do thi bi xao giu bac (doi canh kep), de hoi cau truc do thi co phai
        la thu quan trong khong.

Ham hop ly viet lai bang torch, float64, va phai khop `mo_hinh_thu_tu.loglik` toi 1e-6 truoc khi
khop bat cu gi (`kiem_hop_ly`).
"""
import hashlib

import numpy as np
import torch

torch.set_default_dtype(torch.float64)

AN = 16          # so don vi an cua lop tanh
NHUNG = 16       # chieu nhung cua moi ho gene
NGUONG_NPMI = 0.30
TOI_THIEU_CAP = 5  # mot canh can it nhat 5 bo gen huan luyen mang ca hai ho


def hat_giong(*phan):
    return int(hashlib.md5("|".join(map(str, phan)).encode()).hexdigest()[:8], 16)


# ---------------------------------------------------------------- ham hop ly

def log_p_torch(theta, eta, j, kind):
    """Log xac suat cua khoang quan sat, tung quan sat. kind 0 chinh xac, 1 trai (<=), 2 phai (>)."""
    n = eta.shape[0]
    C = torch.sigmoid(torch.clamp(theta[None, :] - eta[:, None], -30.0, 30.0))
    Cf = torch.cat([C, torch.ones(n, 1)], 1)
    Cp = torch.cat([torch.zeros(n, 1), C], 1)
    i = torch.arange(n)
    cf, cp = Cf[i, j], Cp[i, j]
    p = torch.where(kind == 0, cf - cp, torch.where(kind == 1, cf, 1.0 - cf))
    return torch.log(torch.clamp(p, min=1e-12))


def loglik_torch(theta, beta, X, j, kind):
    """Ban torch cua `mo_hinh_thu_tu.loglik`: log hop ly trung binh moi quan sat."""
    th = torch.as_tensor(np.asarray(theta, dtype=float))
    eta = torch.as_tensor(np.asarray(X, dtype=float)) @ torch.as_tensor(np.asarray(beta, dtype=float))
    lp = log_p_torch(th, eta, torch.as_tensor(np.asarray(j), dtype=torch.long),
                     torch.as_tensor(np.asarray(kind), dtype=torch.long))
    return float(lp.mean())


def ll_tu_eta(theta, eta, j, kind):
    """Log hop ly trung binh tu theta va eta (numpy), cung cong thuc voi `mo_hinh_thu_tu.loglik`."""
    th = torch.as_tensor(np.asarray(theta, dtype=float))
    lp = log_p_torch(th, torch.as_tensor(np.asarray(eta, dtype=float)),
                     torch.as_tensor(np.asarray(j), dtype=torch.long),
                     torch.as_tensor(np.asarray(kind), dtype=torch.long))
    return float(lp.mean())


# ---------------------------------------------------------------- do thi

def do_thi(Xtr, nguong=NGUONG_NPMI, toi_thieu=TOI_THIEU_CAP):
    """Do thi dong xuat hien giua cac ho gene, tinh tren tap HUAN LUYEN.

    Canh (f, g) khi NPMI(f, g) > nguong VA it nhat `toi_thieu` bo gen mang ca hai.
    NPMI = log(p_fg / (p_f p_g)) / (-log p_fg), nam trong [-1, 1].
    """
    B = (np.asarray(Xtr) > 0).astype(float)
    n = len(B)
    c = B.sum(0)
    cc = B.T @ B
    with np.errstate(divide="ignore", invalid="ignore"):
        pf = c / n
        pfg = cc / n
        pmi = np.log(pfg / np.outer(pf, pf))
        npmi = pmi / (-np.log(pfg))
    A = (npmi > nguong) & (cc >= toi_thieu)
    A = A & ~np.eye(len(c), dtype=bool)
    A = A & (pfg < 1.0)                                # ho co mat o MOI bo gen khong mang thong tin
    return A | A.T


def chuan_hoa(A):
    """A_mu = D^-1/2 (A + I) D^-1/2, kieu Kipf va Welling."""
    M = np.asarray(A, dtype=float) + np.eye(len(A))
    d = M.sum(1)
    s = 1.0 / np.sqrt(d)
    return M * s[:, None] * s[None, :]


def xao_giu_bac(A, seed, so_lan=20):
    """Xao do thi bang doi canh kep (Maslov va Sneppen): giu dung bac cua moi dinh.

    Moi buoc lay hai canh (a, b), (c, d) roi doi thanh (a, d), (c, b) neu khong tao vong tu than hay
    canh lap. Lam toi `so_lan` nhan so canh lan doi thanh cong.
    """
    rng = np.random.default_rng(seed)
    E = [tuple(int(v) for v in e) for e in np.argwhere(np.triu(A, 1))]
    m = len(E)
    B = np.zeros_like(A, dtype=bool)
    if m < 2:
        for a, b in E:
            B[a, b] = B[b, a] = True
        return B, 0
    S = set(E)
    muc_tieu, xong, thu = so_lan * m, 0, 0
    while xong < muc_tieu and thu < 200 * muc_tieu:
        thu += 1
        i, k = rng.choice(m, 2, replace=False)
        a, b = E[i]
        c, d = E[k]
        if rng.random() < 0.5:
            c, d = d, c
        if len({a, b, c, d}) < 4:
            continue
        e1, e2 = (min(a, d), max(a, d)), (min(c, b), max(c, b))
        if e1 in S or e2 in S:
            continue
        S.discard(E[i])
        S.discard(E[k])
        S.add(e1)
        S.add(e2)
        E[i], E[k] = e1, e2
        xong += 1
    for a, b in E:
        B[a, b] = B[b, a] = True
    return B, xong


# ---------------------------------------------------------------- mo hinh

class MoHinhHoc(torch.nn.Module):
    """Logit tich luy co kiem duyet voi eta(x) hoc duoc. kieu: 'lin', 'mlp' hoac 'gcn'."""

    def __init__(self, kieu, p, K, th0, seed, A_mu=None, an=AN, nhung=NHUNG):
        super().__init__()
        g = torch.Generator().manual_seed(int(seed))
        self.kieu = kieu
        a0 = np.concatenate([[th0[0]], np.log(np.maximum(np.diff(th0), 1e-2))])
        self.a = torch.nn.Parameter(torch.as_tensor(a0))
        if kieu == "lin":
            self.beta = torch.nn.Parameter(torch.zeros(p))
            self._phat = ["beta"]
        elif kieu == "mlp":
            self.W1 = torch.nn.Parameter(0.5 * torch.randn(p, an, generator=g))
            self.b1 = torch.nn.Parameter(torch.zeros(an))
            self.w2 = torch.nn.Parameter(0.5 * torch.randn(an, generator=g))
            self._phat = ["W1", "w2"]
        elif kieu == "gcn":
            self.register_buffer("A", torch.as_tensor(np.asarray(A_mu, dtype=float)))
            self.E = torch.nn.Parameter(0.5 * torch.randn(p, nhung, generator=g))
            self.Wa = torch.nn.Parameter(torch.randn(nhung, nhung, generator=g) / np.sqrt(nhung))
            self.ba = torch.nn.Parameter(torch.zeros(nhung))
            self.Wb = torch.nn.Parameter(torch.randn(nhung, an, generator=g) / np.sqrt(nhung))
            self.b1 = torch.nn.Parameter(torch.zeros(an))
            self.w2 = torch.nn.Parameter(0.5 * torch.randn(an, generator=g))
            self._phat = ["E", "Wa", "Wb", "w2"]
        else:
            raise ValueError(kieu)

    def theta(self):
        a = self.a
        d = torch.cat([a[:1], torch.exp(torch.clamp(a[1:], -10.0, 10.0))])
        return torch.cumsum(d, 0)

    def H(self):
        """Ma tran 'trong so lop dau' cua moi ho gene, p x an."""
        if self.kieu == "mlp":
            return self.W1
        H1 = torch.tanh(self.A @ self.E @ self.Wa + self.ba)
        return self.A @ H1 @ self.Wb

    def eta(self, X):
        if self.kieu == "lin":
            return X @ self.beta
        return torch.tanh(X @ self.H() + self.b1) @ self.w2

    def phat(self):
        return sum((getattr(self, k) ** 2).sum() for k in self._phat)


def _nguong_dau(j, K):
    n = len(j)
    q = np.clip(np.bincount(j, minlength=K).cumsum()[:-1] / n, 1e-3, 1 - 1e-3)
    return np.log(q / (1 - q))


def fit_hoc(kieu, X, j, kind, K, lam, seed=0, A_mu=None, max_iter=600):
    """Khop toan lo bang L-BFGS (tim buoc Wolfe manh), float64.

    Muc tieu y het `mo_hinh_thu_tu._nll`: TONG am log hop ly cong lam nhan tong binh phuong trong so
    (khong phat nguong, khong phat chan). Tra (theta, ham eta(Z) numpy, thong tin).
    """
    X = np.asarray(X, dtype=float)
    Xt = torch.as_tensor(X)
    jt = torch.as_tensor(np.asarray(j), dtype=torch.long)
    kt = torch.as_tensor(np.asarray(kind), dtype=torch.long)
    m = MoHinhHoc(kieu, X.shape[1], K, _nguong_dau(np.asarray(j), K), seed, A_mu=A_mu)
    opt = torch.optim.LBFGS(m.parameters(), lr=1.0, max_iter=max_iter, max_eval=int(max_iter * 1.5),
                            history_size=20, tolerance_grad=1e-7, tolerance_change=1e-11,
                            line_search_fn="strong_wolfe")

    def muc_tieu():
        opt.zero_grad()
        f = -log_p_torch(m.theta(), m.eta(Xt), jt, kt).sum() + lam * m.phat()
        f.backward()
        return f

    opt.step(muc_tieu)
    with torch.no_grad():
        f = float(-log_p_torch(m.theta(), m.eta(Xt), jt, kt).sum() + lam * m.phat())
    g = torch.cat([p.grad.reshape(-1) for p in m.parameters() if p.grad is not None])
    st = opt.state[opt._params[0]]
    theta = m.theta().detach().numpy().copy()
    m.eval()

    def eta_ham(Z):
        with torch.no_grad():
            return m.eta(torch.as_tensor(np.asarray(Z, dtype=float))).numpy().copy()
    return theta, eta_ham, dict(muc_tieu=f, grad_max=float(g.abs().max()),
                                so_buoc=int(st.get("n_iter", -1)))
