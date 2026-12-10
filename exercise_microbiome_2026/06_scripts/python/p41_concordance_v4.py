"""p41_concordance_v4.py — microbe–clinical screen of the exercisers, version 4 (PI feedback of 2026-10-14).

Why a new version.  The chance-corrected κ (v3.0, p40 — now inside this script) compares the observed direction agreement with what the two variables' own
up/down counts already imply.  When exercise moved both variables in most women (FMD rose in 23/26, L. eligens rose in 20/26 …)
most women agree in direction by that fact alone, so κ is small and P is large even when 17 of 21 arrows point the same way;
and when the two variables shifted in opposite directions (L. eligens up in 19, waist down in 18) a 13/25 split comes out as
κ > 0.  That is correct for the question "is there coupling beyond the shared exercise effect", but it is not what the eye sees
in the arrow plots, and the PI wants the primary statistic to follow the picture.  κ is kept as the supplementary check.

Statistics per pair (exercisers only, n = 28; a woman is used when both of her changes are non-zero)
  A      directional agreement = share of women whose two changes have the same sign (reported as same / used).
         P_A: exact two-sided binomial test of the agreeing count against 1/2 ("direction unrelated").
  C_w    magnitude-weighted agreement (PRIMARY): Σ s_i·w_i / Σ w_i, s_i = sign(Δx_i)·sign(Δy_i),
         w_i = sqrt(z_x,i · z_y,i), z = |Δ| / median non-zero |Δ| of that axis in the exercisers, winsorised at Z_CAP.
         A woman who barely moved on either axis contributes almost nothing — no separate near-zero rule is needed.
         P_C: sign-flip randomisation — under "direction unrelated" each s_i is ±1 with probability 1/2 independently of
         w_i; exact enumeration when used <= 20 women, otherwise B_FLIP Monte-Carlo draws; two-sided.
  κ_w    chance-corrected directional concordance of p40 (within-arm permutation null; near-zero spike-and-slab rule) — SUPPLEMENT.
  κ_m    κ with the magnitude weights of C_w (within-arm permutation null) — SUPPLEMENT (shows that weighting alone does not
         change the κ picture; the difference between C_w and κ is the null, not the weights).
  Δρ     partial Spearman correlation of the two changes given age and baseline BMI.
  Consensus = C_w P < 0.05 and Δρ P < 0.05 with the same sign;  rank_consensus = the worse of the two ranks.
  Assessable (for C_w / A): used >= MIN_USED women.  κ additionally needs >= 3 rises and >= 3 falls on both axes.

Honest note on the null.  P_A and P_C test "direction unrelated".  When exercise shifted both variables in nearly everyone the two
directions are related through exercise, so a small P_C says "the two moved together across women", not "coupled beyond the shared
shift".  The calibration therefore permutes the clinical table within arm (keeps each variable's shift) — the number of pairs selected
by C_w in shuffled data is reported next to the observed number and is expected to be large for co-shifting variables.  κ is the
statistic that removes the shift; both are shown.

Variables: the 29-variable clinical panel + 10 haematology variables (WBC, RBC, Hb, Hct, lymphocytes, monocytes, eosinophils,
basophils, platelets, erythropoietin) = 39.  Taxa: named genera / species, participant prevalence >= PREV, mean >= MREL (181).
Outputs: 05_output/41_screen_pairs.tsv, 41_screen_selected.tsv, 41_screen_calibration.tsv, 41_screen_nearzero.tsv; cache _conc41.pkl."""
import os, sys, pickle, re, itertools
from p00_setup import *
from scipy import stats
from scipy.special import gammaln

PREV, MREL = 0.30, 0.0002
Z_CAP, MIN_USED = 3.0, 10
POST, MAX_EXCL, MIN_FOR_MIX = 0.5, 0.40, 10                 # κ_w near-zero rule (v3.0, p40 — now inside this script)
NU, TAU_MIN, TAU_MAX, PI_MAX = 4.0, 0.01, 0.20, 0.40
MIN_MINOR, SEL_P, STRONG = 3, 0.05, 0.01
B_MAIN, B_FINE, REFINE_P, B_FLIP, B_CAL, R_NULL, SEED = 9999, 999_999, 0.01, 99_999, 999, 100, 41
HEMA = ['WBC', 'RBC', 'Hb', 'Hct', 'Lymphocyte', 'Monocyte', 'Eosinophil', 'Basophil', 'Platelet', 'Erythropoietin']

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); subj = D['subj']; GRP = subj.Group
W = subj.index[GRP != 'Control']; ST = GRP.loc[W].values; n = len(W)
DIC = pd.read_csv(f'{IN}/06_clinical_dictionary.tsv', sep='\t'); LAB = dict(zip(DIC.Variable, DIC.Label)); DOM = dict(zip(DIC.Variable, DIC.Domain))
VARS = list(CLIN_PANEL) + [v for v in HEMA if v in D['delta'].columns]
_PH = re.compile(r'^(sp\d+|[A-Z]{1,6}[-_]?\d[\w-]*)$')
def named(t): toks = str(t).split(' '); return toks[0] not in ('Unclassified', 'Uncl.') and not any(_PH.match(x) for x in toks)

TAXA = []
for lv in ['Genus', 'Species']:
    cnt = D['counts'][lv]; rel = D['rel'][lv]; smp = list('B' + W) + list('A' + W)
    prev = pd.Series(((cnt.loc[:, 'B' + W].values > 0) | (cnt.loc[:, 'A' + W].values > 0)).mean(1), index=cnt.index); mr = rel.loc[smp].mean(0)
    for f in D['clr'][lv].columns:
        if named(f) and prev[f] >= PREV and mr[f] >= MREL: TAXA.append(dict(level=lv, taxon=f, prevalence=prev[f], mean_rel_pct=100 * mr[f]))
TAXA = pd.DataFrame(TAXA).reset_index(drop=True)

def taxon_delta(level, taxon):
    C = D['clr'][level]; cnt = D['counts'][level]; d = C.loc['A' + W, taxon].values - C.loc['B' + W, taxon].values
    d[(cnt.loc[taxon, 'A' + W].values == 0) & (cnt.loc[taxon, 'B' + W].values == 0)] = 0.0; return d
DX = np.column_stack([taxon_delta(r.level, r.taxon) for _, r in TAXA.iterrows()])
YD = D['delta'].loc[W, VARS].values.astype(float)
age = subj.Age.loc[W].values.astype(float); bmi = D['before'].BMI.loc[W].values.astype(float)

# ------------------------------------------------------------------ magnitude weights
def zscale(d):
    """|Δ| / median non-zero |Δ| of the axis, winsorised at Z_CAP (0 stays 0; NaN stays NaN)."""
    a = np.abs(np.asarray(d, float)); nz = a[(a > 0) & np.isfinite(a)]; m = np.median(nz) if len(nz) else 1.0
    return np.minimum(a / m, Z_CAP)
ZX = np.column_stack([zscale(DX[:, j]) for j in range(DX.shape[1])]); ZY = np.column_stack([zscale(YD[:, j]) for j in range(YD.shape[1])])

# ------------------------------------------------------------------ near-zero spike-and-slab (for κ_w; unchanged from v3.0)
def _t(x, mu, s): z = (x - mu) / s; return np.exp(gammaln((NU + 1) / 2) - gammaln(NU / 2) - 0.5 * np.log(NU * np.pi) - np.log(s) - (NU + 1) / 2 * np.log1p(z * z / NU))
def _n0(x, tau): return np.exp(-0.5 * (x / tau) ** 2) / (tau * np.sqrt(2 * np.pi))
def fit_slab(x, iters=300):
    mu = np.median(x); s = 1.4826 * np.median(np.abs(x - mu)) + 1e-9
    for _ in range(iters):
        u = (NU + 1) / (NU + ((x - mu) / s) ** 2); mu = (u * x).sum() / u.sum(); s = np.sqrt((u * (x - mu) ** 2).mean())
    return mu, s, np.log(_t(x, mu, s)).sum()
def fit_spike_slab(x, iters=500):
    mu0, s0, _ = fit_slab(x); S = np.median(np.abs(x)); best = None
    for p0 in (0.15, 0.30, 0.45):
        pi, tau, mu, s, ll0 = min(p0, PI_MAX), 0.1 * S, mu0, s0, -np.inf
        for _ in range(iters):
            a = pi * _n0(x, tau); b = (1 - pi) * _t(x, mu, s); tot = a + b; r = a / tot; ll = np.log(tot).sum()
            if abs(ll - ll0) < 1e-9: break
            ll0 = ll; u = (NU + 1) / (NU + ((x - mu) / s) ** 2); w = (1 - r) * u
            pi = min(r.mean(), PI_MAX); mu = (w * x).sum() / w.sum(); s = np.sqrt((w * (x - mu) ** 2).sum() / (1 - r).sum())
            tau = np.sqrt((r * x * x).sum() / max(r.sum(), 1e-12)); tau = min(max(tau, TAU_MIN * S), TAU_MAX * S)
        if best is None or ll0 > best[-1]: best = (pi, tau, mu, s, ll0)
    return best
NZ = []
def nearzero_mask(d, name, kind, keep_record=True):
    a = np.asarray(d, float); m = (a != 0) & np.isfinite(a); x = a[m]; out = np.zeros(len(a), bool)
    info = dict(axis=name, kind=kind, n_nonzero=int(len(x)), fitted=False, n_excluded=0, cut=np.nan, median_abs=float(np.median(np.abs(x))) if len(x) else np.nan, pi=np.nan, tau=np.nan, mu=np.nan, sigma=np.nan, dBIC=np.nan)
    if len(x) >= MIN_FOR_MIX:
        mu1, s1, ll1 = fit_slab(x); pi, tau, mu, s, ll = fit_spike_slab(x); n_ = len(x)
        dbic = (-2 * ll1 + 2 * np.log(n_)) - (-2 * ll + 4 * np.log(n_)); info.update(pi=pi, tau=tau, mu=mu, sigma=s, dBIC=dbic)
        if dbic > 0:
            post = pi * _n0(x, tau) / (pi * _n0(x, tau) + (1 - pi) * _t(x, mu, s)); sel = post >= POST
            if sel.sum() > MAX_EXCL * len(a): thr = np.sort(np.abs(x[sel]))[int(MAX_EXCL * len(a)) - 1]; sel &= np.abs(x) <= thr
            out[np.where(m)[0][sel]] = True; info.update(fitted=True, n_excluded=int(out.sum()), cut=float(np.abs(x[sel]).max()) if sel.any() else np.nan)
    if keep_record: NZ.append(info)
    return out
NZ_X = np.column_stack([nearzero_mask(DX[:, j], TAXA.taxon[j], 'taxon') for j in range(DX.shape[1])])
NZ_Y = np.column_stack([nearzero_mask(YD[:, j], VARS[j], 'clinical') for j in range(YD.shape[1])])

# ------------------------------------------------------------------ agreement statistics (A, C_w) with sign-flip P
def flip_p(s, w, rng, B=B_FLIP):
    """two-sided sign-flip P for T = Σ s·w (s = ±1): exact over all 2^n sign patterns when n <= 20, else Monte Carlo."""
    T = float((s * w).sum()); nn = len(w)
    if nn == 0: return np.nan
    if nn <= 20:
        # exact: distribution of Σ ±w via convolution on a grid is overkill; enumerate signs in chunks
        tot = 0; cnt = 0
        for k in range(0, 2 ** nn, 1 << 16):
            idx = np.arange(k, min(k + (1 << 16), 2 ** nn)); bits = ((idx[:, None] >> np.arange(nn)) & 1) * 2 - 1
            Tp = bits @ w; cnt += int((np.abs(Tp) >= abs(T) - 1e-12).sum()); tot += len(idx)
        return cnt / tot
    S = rng.choice([-1.0, 1.0], size=(B, nn)); Tp = S @ w
    return (1 + int((np.abs(Tp) >= abs(T) - 1e-12).sum())) / (B + 1)

def agreement(x, y, zx, zy, rng):
    """A (unweighted) and C_w (weighted) agreement for one pair, with exact / Monte-Carlo sign-flip P."""
    ok = np.isfinite(y) & np.isfinite(x); s = np.sign(x) * np.sign(y); used = ok & (s != 0)
    nu = int(used.sum()); same = int((s[used] > 0).sum())
    if nu < MIN_USED: return dict(n_used=nu, n_same=same, A=np.nan, P_A=np.nan, C_w=np.nan, P_C=np.nan, w_same=np.nan, w_tot=np.nan)
    w = np.sqrt(zx[used] * zy[used]); su = s[used]
    return dict(n_used=nu, n_same=same, A=same / nu, P_A=stats.binomtest(same, nu, 0.5).pvalue, C_w=float((su * w).sum() / w.sum()), P_C=flip_p(su, w, rng),
                w_same=float(w[su > 0].sum()), w_tot=float(w.sum()))

# ------------------------------------------------------------------ κ (v3.0 form; weights optional)
def strat_perms(strata, B, rng):
    idx = np.tile(np.arange(len(strata)), (B, 1))
    for s_ in np.unique(strata):
        pos = np.where(strata == s_)[0]; idx[:, pos] = pos[rng.permuted(np.tile(np.arange(len(pos)), (B, 1)), axis=1)]
    return idx
def kappa(dci, e0): return np.where(dci >= e0, (dci - e0) / (1 - e0), (dci - e0) / (1 + e0))
def concord(X, y, zx, zy, st, B, rng, chunk=1000):
    """X: n x p taxon changes, y: n clinical changes; zx / zy: per-woman weights on each axis (0 = not used)."""
    m = ~np.isnan(y); X, y, zx, zy, st = X[m], y[m], zx[m], zy[m], st[m]
    sx, sy = np.sign(X), np.sign(y); Wt = np.sqrt(zx * zy[:, None]); S = sx * sy[:, None]
    with np.errstate(invalid='ignore', divide='ignore'): dci = (Wt * S).sum(0) / Wt.sum(0)
    idx = strat_perms(st, B, rng); ge = np.zeros(X.shape[1]); le = ge.copy(); s1 = ge.copy()
    for a in range(0, B, chunk):
        I = idx[a:a + chunk]; Wp = np.sqrt(zx[None] * zy[I][:, :, None]); Sp = sx[None] * sy[I][:, :, None]
        with np.errstate(invalid='ignore', divide='ignore'): dp = (Wp * Sp).sum(1) / Wp.sum(1)
        ge += (dp >= dci - 1e-12).sum(0); le += (dp <= dci + 1e-12).sum(0); s1 += np.nansum(dp, 0)
    E0 = s1 / B; k = kappa(dci, E0); P = np.minimum(1, 2 * np.minimum((1 + ge) / (B + 1), (1 + le) / (B + 1)))
    agree = (np.sign(dci) == np.sign(k)) & (dci != 0)
    xu, xd = ((sx > 0) & (Wt > 0)).sum(0), ((sx < 0) & (Wt > 0)).sum(0); yu, yd = int(((sy > 0) & (zy > 0)).sum()), int(((sy < 0) & (zy > 0)).sum())
    assess = (np.minimum(xu, xd) >= MIN_MINOR) & (min(yu, yd) >= MIN_MINOR)
    return dict(DCI=dci, E0=E0, kappa=k, P=np.where(assess, np.where(agree, P, 1.0), np.nan), assessable=assess, n_same=((S > 0) & (Wt > 0)).sum(0), n_opp=((S < 0) & (Wt > 0)).sum(0), n_used=(Wt > 0).sum(0))
def refine(X, y, zx, zy, st, dci, B, rng, block=20000):
    m = ~np.isnan(y); X, y, zx, zy, st = X[m], y[m], zx[m], zy[m], st[m]
    sx, sy = np.sign(X), np.sign(y); ge = np.zeros(X.shape[1]); le = ge.copy(); done = 0
    while done < B:
        b = min(block, B - done); I = strat_perms(st, b, rng); Wp = np.sqrt(zx[None] * zy[I][:, :, None]); Sp = sx[None] * sy[I][:, :, None]
        with np.errstate(invalid='ignore', divide='ignore'): dp = (Wp * Sp).sum(1) / Wp.sum(1)
        ge += (dp >= dci - 1e-12).sum(0); le += (dp <= dci + 1e-12).sum(0); done += b
    return np.minimum(1, 2 * np.minimum((1 + ge) / (B + 1), (1 + le) / (B + 1)))

def kappa_screen(YD_, NZY_, ZY_, B, rng):
    ZXw = (~NZ_X & (DX != 0)).astype(float); rows = {}
    for j in range(len(VARS)):
        y = YD_[:, j]; zyw = (~NZY_[:, j] & (y != 0)).astype(float)
        rows[j] = (concord(DX, y, ZXw, zyw, ST, B, rng), concord(DX, y, ZX, ZY_[:, j], ST, B, rng))      # (κ_w, κ_m)
    return rows

def agreement_screen(YD_, ZY_, rng, B=B_FLIP):
    """C_w / A for every pair, vectorised per clinical variable: one sign-flip matrix F (B x n) per variable, applied to all taxa at once
    (a woman not used by a pair has weight 0, so her flip does not matter).  Monte-Carlo P with B draws for every pair."""
    out = {k: np.full((DX.shape[1], len(VARS)), np.nan) for k in ['n_used', 'n_same', 'A', 'P_A', 'C_w', 'P_C', 'w_same', 'w_tot']}
    for j in range(len(VARS)):
        y = YD_[:, j]; ok = np.isfinite(y); s = np.sign(DX[ok]) * np.sign(y[ok])[:, None]; w = np.sqrt(ZX[ok] * ZY_[ok, j][:, None]) * (s != 0)
        used = (s != 0).sum(0); same = (s > 0).sum(0); T = (s * w).sum(0); wt = w.sum(0)
        F = rng.choice([-1.0, 1.0], size=(B, int(ok.sum()))); Tp = F @ w
        P = (1 + (np.abs(Tp) >= np.abs(T)[None] - 1e-12).sum(0)) / (B + 1)
        ass = used >= MIN_USED
        out['n_used'][:, j] = used; out['n_same'][:, j] = same; out['w_same'][:, j] = (w * (s > 0)).sum(0); out['w_tot'][:, j] = wt
        with np.errstate(invalid='ignore', divide='ignore'):
            out['A'][:, j] = np.where(ass, same / used, np.nan); out['C_w'][:, j] = np.where(ass, T / wt, np.nan); out['P_C'][:, j] = np.where(ass, P, np.nan)
        out['P_A'][:, j] = [stats.binomtest(int(a), int(u), 0.5).pvalue if u >= MIN_USED else np.nan for a, u in zip(same, used)]
    return out

def fast_cw_count(YD_, ZY_, rng, B=1999):
    """calibration helper: C_w P < SEL_P count for a (permuted) clinical table, Monte-Carlo sign-flip P with B draws (vectorised per variable)."""
    cnt = 0; cntA = 0
    for j in range(len(VARS)):
        y = YD_[:, j]; ok = np.isfinite(y)
        s = np.sign(DX[ok]) * np.sign(y[ok])[:, None]; w = np.sqrt(ZX[ok] * ZY_[ok, j][:, None]) * (s != 0)
        used = (s != 0).sum(0); T = (s * w).sum(0); F = rng.choice([-1.0, 1.0], size=(B, ok.sum()))
        Tp = np.einsum('bn,np->bp', F, w); P = (1 + (np.abs(Tp) >= np.abs(T)[None] - 1e-12).sum(0)) / (B + 1)
        cnt += int(((P < SEL_P) & (used >= MIN_USED)).sum())
        same = (s > 0).sum(0); pa = np.array([stats.binomtest(int(a), int(u), 0.5).pvalue if u >= MIN_USED else np.nan for a, u in zip(same, used)])
        cntA += int(np.nansum(pa < SEL_P))
    return cnt, cntA

if __name__ == '__main__':
    rng = np.random.default_rng(SEED)
    print(f'exercisers n = {n}; {len(TAXA)} taxa × {len(VARS)} variables = {len(TAXA) * len(VARS)} pairs')
    AG = agreement_screen(YD, ZY, rng)
    KP = kappa_screen(YD, NZ_Y, ZY, B_MAIN, rng)
    RD, PD, _ = partial_spearman_block(DX, YD, np.column_stack([age, bmi]))
    rows = []
    for j, v in enumerate(VARS):
        kw, km = KP[j]
        for t in range(DX.shape[1]):
            rows.append(dict(level=TAXA.level[t], taxon=TAXA.taxon[t], prevalence=TAXA.prevalence[t], mean_rel_pct=TAXA.mean_rel_pct[t], variable=v, label=LAB.get(v, v), domain=DOM.get(v, ''), n=n,
                             n_used=int(AG['n_used'][t, j]), n_same=int(AG['n_same'][t, j]), A=AG['A'][t, j], P_A=AG['P_A'][t, j], C_w=AG['C_w'][t, j], P_C=AG['P_C'][t, j], w_same=AG['w_same'][t, j], w_tot=AG['w_tot'][t, j],
                             kappa_assessable=bool(kw['assessable'][t]), kappa_w=kw['kappa'][t], P_kappa_w=kw['P'][t], DCI=kw['DCI'][t], E0=kw['E0'][t], n_same_kw=int(kw['n_same'][t]), n_opp_kw=int(kw['n_opp'][t]), n_used_kw=int(kw['n_used'][t]),
                             kappa_m=km['kappa'][t], P_kappa_m=km['P'][t], rho_delta=RD[t, j], P_delta=PD[t, j]))
    T = pd.DataFrame(rows); T['assessable'] = T.n_used >= MIN_USED
    tix = {(a, b): i for i, (a, b) in enumerate(zip(TAXA.level, TAXA.taxon))}
    for v, G in T[T.kappa_assessable & (T.P_kappa_w < REFINE_P)].groupby('variable', sort=False):
        j = VARS.index(v); y = YD[:, j]; cols = [tix[(a, b)] for a, b in zip(G.level, G.taxon)]
        zyw = (~NZ_Y[:, j] & (y != 0)).astype(float); ZXw = (~NZ_X[:, cols] & (DX[:, cols] != 0)).astype(float)
        T.loc[G.index, 'P_kappa_w'] = refine(DX[:, cols], y, ZXw, zyw, ST, G.DCI.values, B_FINE, rng)
    for pc, qc, m_ in [('P_C', 'q_C', T.assessable), ('P_A', 'q_A', T.assessable), ('P_kappa_w', 'q_kappa_w', T.kappa_assessable), ('P_delta', 'q_delta', np.ones(len(T), bool))]:
        T[qc] = np.nan; T.loc[m_, qc] = bh(T.loc[m_, pc])
    T['rank_C'] = T.P_C.rank(method='min', na_option='bottom'); T['rank_delta'] = T.P_delta.rank(method='min', na_option='bottom'); T['rank_consensus'] = T[['rank_C', 'rank_delta']].max(1)
    T['same_sign'] = np.sign(T.C_w) == np.sign(T.rho_delta)
    T['consensus'] = (T.P_C < SEL_P) & (T.P_delta < SEL_P) & T.same_sign
    T['direction'] = np.where(T.C_w > 0, 'same', 'opposite'); T['selected'] = (T.P_C < SEL_P) | (T.P_delta < SEL_P)
    A_ = T[T.assessable]
    print(f'assessable (>= {MIN_USED} women used) {len(A_)}; C_w P < 0.05 {int((A_.P_C < SEL_P).sum())} (< 0.01 {int((A_.P_C < STRONG).sum())}); A P < 0.05 {int((A_.P_A < SEL_P).sum())}; '
          f'Δρ P < 0.05 {int((A_.P_delta < SEL_P).sum())}; consensus {int(T.consensus.sum())}; κ_w P < 0.05 {int((T.P_kappa_w < SEL_P).sum())} of {int(T.kappa_assessable.sum())} assessable; '
          f'smallest q: C_w {T.q_C.min():.3f}, Δρ {T.q_delta.min():.3f}, κ_w {T.q_kappa_w.min():.3f}')
    # ---------------- calibration: clinical table permuted within arm (C_w, A, Δρ, consensus)
    cal = []
    for b in range(R_NULL + 1):
        if b == 0: YDn, ZYn = YD, ZY
        else:
            p = np.empty(n, int)
            for s_ in np.unique(ST):
                pos = np.where(ST == s_)[0]; p[pos] = rng.permutation(pos)
            YDn, ZYn = YD[p], ZY[p]
        cC, cA = fast_cw_count(YDn, ZYn, rng)
        _, Pr, _ = partial_spearman_block(DX, YDn, np.column_stack([age, bmi]))
        cal.append(dict(replicate='observed' if b == 0 else f'null_{b}', C_005=cC, A_005=cA, delta_005=int(np.nansum(Pr < SEL_P))))
        if b and b % 25 == 0: print(f'  null {b}/{R_NULL}')
    CAL = pd.DataFrame(cal); O, N = CAL.iloc[0], CAL.iloc[1:]
    for c in ['C_005', 'A_005', 'delta_005']: print(f'  {c}: observed {O[c]} | null mean {N[c].mean():.1f}, 95th {N[c].quantile(0.95):.0f} | P(null ≥ obs) {(1 + (N[c] >= O[c]).sum()) / (len(N) + 1):.3f}')
    SEL = T[T.selected].sort_values('rank_consensus').reset_index(drop=True)
    write_table(T.sort_values('rank_consensus'), '41_screen_pairs'); write_table(SEL, '41_screen_selected'); write_table(CAL, '41_screen_calibration'); write_table(pd.DataFrame(NZ), '41_screen_nearzero')
    pickle.dump(dict(T=T, SEL=SEL, CAL=CAL, TAXA=TAXA, NZ_X=NZ_X, NZ_Y=NZ_Y, ZX=ZX, ZY=ZY, VARS=VARS, W=W, ST=ST, PREV=PREV, MREL=MREL), open(f'{OUT}/_conc41.pkl', 'wb'))
    print(T.sort_values('rank_consensus').head(25)[['taxon', 'label', 'mean_rel_pct', 'n_same', 'n_used', 'C_w', 'P_C', 'P_A', 'kappa_w', 'P_kappa_w', 'rho_delta', 'P_delta']].round(3).to_string(index=False))
