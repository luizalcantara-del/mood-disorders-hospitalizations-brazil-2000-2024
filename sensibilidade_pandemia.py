"""Analises de sensibilidade para a pandemia (2020-2021) - IJERPH 4714596, rodada 2.
Uso: python sensibilidade_pandemia.py analise_mabelle.py extracao_TabNet_SIH_2026-12-14.txt populacao_IBGE_2018_SIDRA7358.csv pasta_saida

1) Joinpoint nacional e por regiao (ambos os sexos) com variavel indicadora para 2020-2021.
2) VPA 2016-2024 por regiao, sexo e faixa etaria com indicadoras para 2020 e 2021
   (retira esses dois anos da estimativa da inclinacao), com correcao de Benjamini-Hochberg.
Reaproveita as funcoes do script principal (analise_mabelle.py), que nao e alterado."""
import sys, os, runpy, itertools
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

MAIN, TN_FILE, POP_FILE, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
argv = sys.argv
sys.argv = [MAIN, TN_FILE, POP_FILE, OUT]
ns = runpy.run_path(MAIN)
sys.argv = argv
df, prais, REGS, GR, Y, reg, nat, st = (ns[k] for k in ['df', 'prais', 'REGS', 'GR', 'Y', 'reg', 'nat', 'st'])


def pct(b):
    return float((10 ** b - 1) * 100)


def joinpoint_cov(years, rate, maxk=2, minseg=4):
    x = np.asarray(years, float); y = np.log10(np.asarray(rate, float)); n = len(x)
    cov = ((x == 2020) | (x == 2021)).astype(float)

    def fit(brks):
        X = np.column_stack([np.ones_like(x), x - x.mean()] + [np.clip(x - b, 0, None) for b in brks] + [cov])
        m, rho, dw = prais(y, X)
        return m, dw

    def sse(brks):
        try:  # combinacao candidata com rho fora de (-1, 1) e descartada
            with np.errstate(all='ignore'):
                v = np.sum(fit(brks)[0].resid ** 2)
        except Exception:
            return np.inf
        return v if np.isfinite(v) else np.inf

    cands = list(x[minseg - 1:n - minseg])
    best = {0: ([], sse([]))}
    for k in range(1, maxk + 1):
        bb = None
        for combo in itertools.combinations(cands, k):
            if k > 1 and min(np.diff(combo)) < minseg - 1:
                continue
            s = sse(combo)
            if bb is None or s < bb[1]:
                bb = (list(combo), s)
        best[k] = bb
    bic = {k: n * np.log(v[1] / n) + (2 + 2 * k + 1 + 1) * np.log(n) for k, v in best.items()}
    k = min(bic, key=bic.get); brks = best[k][0]
    m, dw = fit(brks); t = stats.t.ppf(.975, m.df_resid); V = m.cov_params()
    edges = [x[0]] + brks + [x[-1]]; segs = []
    for i in range(k + 1):
        c = np.zeros(len(m.params)); c[1] = 1; c[2:2 + i] = 1
        b = c @ m.params; se = np.sqrt(c @ V @ c)
        segs.append(dict(start=int(edges[i]), end=int(edges[i + 1]), apc=pct(b), lo=pct(b - t * se), hi=pct(b + t * se)))
    c = np.zeros(len(m.params)); c[1] = 1
    for i, b_ in enumerate(brks):
        c[2 + i] = (x[-1] - b_) / (x[-1] - x[0])
    b = c @ m.params; se = np.sqrt(c @ V @ c)
    g, sg = m.params[-1], m.bse[-1]
    return dict(brks=[int(v) for v in brks], segs=segs, aapc=(pct(b), pct(b - t * se), pct(b + t * se)),
                level=(pct(g), pct(g - t * sg), pct(g + t * sg), float(m.pvalues[-1])), dw=float(dw))


rows = []
for lab, key in [('Brazil', None)] + [(rg, (rg, 'Both')) for rg in REGS]:
    r = nat[('int', 'Both')]['r'] if key is None else reg[key]['r']
    orig = nat[('int', 'Both')]['j'] if key is None else reg[key]['j']
    o = joinpoint_cov(Y, r.values)
    for s in o['segs']:
        rows.append(dict(series=lab, breakpoints_main=' '.join(map(str, orig['brks'])), breakpoints_indicator=' '.join(map(str, o['brks'])),
                         start=s['start'], end=s['end'], apc=s['apc'], lo=s['lo'], hi=s['hi'],
                         aapc=o['aapc'][0], aapc_lo=o['aapc'][1], aapc_hi=o['aapc'][2],
                         level_pct=o['level'][0], level_lo=o['level'][1], level_hi=o['level'][2], level_p=o['level'][3], dw=o['dw']))
A = pd.DataFrame(rows)
A.to_csv(f'{OUT}/tableS3_joinpoint_indicador_2020_2021.csv', index=False)


def prais_co(y, X, maxit=200, tol=1e-8):
    """Prais-Winsten iterado como no script principal. Se a autocorrelacao estimada sai de (-1, 1),
    a primeira observacao e retirada (Cochrane-Orcutt), que e o que o prais do Stata faz."""
    y = np.asarray(y, float); X = np.asarray(X, float); rho = 0.0

    def tr(rho):
        if abs(rho) >= 1:
            return y[1:] - rho * y[:-1], X[1:] - rho * X[:-1]
        f = np.sqrt(1 - rho ** 2)
        return np.r_[f * y[0], y[1:] - rho * y[:-1]], np.vstack([f * X[0], X[1:] - rho * X[:-1]])
    for _ in range(maxit):
        ys, Xs = tr(rho)
        m = sm.OLS(ys, Xs).fit(); e = y - X @ m.params
        rn = np.sum(e[1:] * e[:-1]) / np.sum(e[:-1] ** 2)
        if abs(rn - rho) < tol:
            rho = rn; break
        rho = rn
    ys, Xs = tr(rho)
    return sm.OLS(ys, Xs).fit(), float(rho)


def apc_ind(years, rate):
    years = np.asarray(years, float); rate = np.asarray(rate, float)
    X = np.column_stack([np.ones_like(years), years - years.mean(), (years == 2020).astype(float), (years == 2021).astype(float)])
    m, rho = prais_co(np.log10(rate), X)
    b, se = m.params[1], m.bse[1]; t = stats.t.ppf(.975, m.df_resid)
    return dict(apc_s=pct(b), lo_s=pct(b - t * se), hi_s=pct(b + t * se), p_s=float(m.pvalues[1]), rho_s=rho)


rows = []
for rg in REGS:
    for s in ['Female', 'Male']:
        for g in GR:
            d = df[(df.regiao == rg) & (df.sexo == s) & (df.grp == g)].set_index('ano').sort_index()
            r = (d['int'] / d['pop'] * 1e5).loc[2016:2024]
            a = apc_ind(r.index.values, r.values) if (r > 0).all() else dict(apc_s=np.nan, lo_s=np.nan, hi_s=np.nan, p_s=np.nan, rho_s=np.nan)
            rows.append(dict(reg=rg, sex=s, grp=g, **a))
S = pd.DataFrame(rows); ok = S.p_s.notna()
S.loc[ok, 'q_s'] = multipletests(S.loc[ok, 'p_s'], method='fdr_bh')[1]
S['trend_s'] = np.where(S.q_s < 0.05, np.where(S.apc_s > 0, 'up', 'down'), 'stable'); S.loc[~ok, 'trend_s'] = '-'
M = st.merge(S, on=['reg', 'sex', 'grp'])
M[['reg', 'sex', 'grp', 'apc', 'lo', 'hi', 'p', 'q', 'trend', 'apc_s', 'lo_s', 'hi_s', 'p_s', 'q_s', 'trend_s', 'rho_s']].to_csv(f'{OUT}/tableS4_vpa_idade_q_e_sensibilidade.csv', index=False)

print(A[['series', 'breakpoints_main', 'breakpoints_indicator', 'start', 'end', 'apc', 'lo', 'hi']].round(2).to_string(index=False))
print('principal:', M.trend.value_counts().to_dict(), '| sem 2020-2021:', M.trend_s.value_counts().to_dict())
mm = M[M.apc_s.notna() & M.apc.notna()]
print('diferenca absoluta mediana do VPA:', round(float((mm.apc - mm.apc_s).abs().median()), 2),
      '| mesmo sinal:', int((np.sign(mm.apc) == np.sign(mm.apc_s)).sum()), 'de', len(mm),
      '| classificacao diferente:', int((mm.trend != mm.trend_s).sum()))
y = M[M.grp.isin(['1-14', '15-19', '20-24', '25-29'])]
print('1-29 anos em aumento: principal', int((y.trend == 'up').sum()), '| sem 2020-2021', int((y.trend_s == 'up').sum()), 'de', len(y))
