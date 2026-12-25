"""Reanalise IJERPH 4714596 - internacoes e obitos hospitalares por transtornos de humor, Brasil 2000-2024.
Entradas: saida bruta do TabNet (SIH/SUS por local de residencia, extraida em 14/12/2026)
e Projecao da Populacao IBGE revisao 2018 (SIDRA 7358)."""
import io, re, itertools, json, os, sys
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

TN_FILE, POP_FILE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
raw = open(TN_FILE, encoding='utf-8').read()
tn = pd.read_csv(io.StringIO(raw.split('\n#####RAW#####\n')[0]))
pop = pd.read_csv(POP_FILE)

REG = {1: 'North', 2: 'Northeast', 3: 'Southeast', 4: 'South', 5: 'Central-West'}
SEX = {1: 'Male', 2: 'Female'}
REGS = ['North', 'Northeast', 'Southeast', 'South', 'Central-West']
GR = ['1-14', '15-19', '20-24', '25-29', '30-34', '35-39', '40-44', '45-49', '50-54', '55-59', '60-64', '65-69', '70-74', '75-79']
W = {'1-14': 8.86 * 4 / 5 + 8.69 + 8.60, '15-19': 8.47, '20-24': 8.22, '25-29': 7.93, '30-34': 7.61, '35-39': 7.15,
     '40-44': 6.59, '45-49': 6.04, '50-54': 5.37, '55-59': 4.55, '60-64': 3.72, '65-69': 2.96, '70-74': 2.21, '75-79': 1.52}
Y = np.arange(2000, 2025)


def grp(f):
    f = f.replace('  ', ' ')
    if f in ('1 a 4 anos', '5 a 9 anos', '10 a 14 anos'):
        return '1-14'
    m = re.match(r'(\d+) a (\d+) anos', f)
    if m and int(m.group(1)) >= 15 and int(m.group(2)) <= 79:
        return f'{m.group(1)}-{m.group(2)}'
    return None


def build(tn, pop):
    t = tn.copy(); t['grp'] = t.faixa.map(grp)
    excl = t[t.grp.isna() & (((t.fonte == 'TO') & (t.ano <= 2007)) | ((t.fonte == 'TN') & t.ano.between(2008, 2024)))].groupby(['desfecho', 'faixa'])['n'].sum()
    t = t[t.grp.notna()]
    t = t[((t.fonte == 'TO') & (t.ano <= 2007)) | ((t.fonte == 'TN') & (t.ano.between(2008, 2024)))]
    t['regiao'] = t.regiao.map(REG); t['sexo'] = t.sexo.map(SEX)
    c = t.groupby(['desfecho', 'regiao', 'sexo', 'grp', 'ano'])['n'].sum().unstack('desfecho').fillna(0).reset_index()
    p = pop.copy(); p['sexo'] = p.sexo.map({'Homens': 'Male', 'Mulheres': 'Female'}); p = p.rename(columns={'reg': 'regiao'})
    p['regiao'] = p.regiao.replace({'Norte': 'North', 'Nordeste': 'Northeast', 'Sudeste': 'Southeast', 'Sul': 'South', 'Centro-Oeste': 'Central-West'})
    piv = p.pivot_table(index=['regiao', 'sexo', 'ano'], columns='idade', values='pop', aggfunc='sum')
    rows = []
    for g in GR:
        v = piv['0 a 4 anos'] - piv['0 ano'] + piv['5 a 9 anos'] + piv['10 a 14 anos'] if g == '1-14' else piv[g.replace('-', ' a ') + ' anos']
        rows.append(v.rename('pop').reset_index().assign(grp=g))
    P = pd.concat(rows)
    df = P.merge(c, on=['regiao', 'sexo', 'grp', 'ano'], how='left').fillna({'int': 0, 'obi': 0})
    return df, excl


def prais(y, X, maxit=200, tol=1e-8, years=None):
    """Prais-Winsten iterado (rho por regressao dos residuos, como o prais do Stata).
    Com lacunas na serie (years nao consecutivos), a observacao apos a lacuna e tratada
    como primeira observacao de um novo trecho, como faz o Stata."""
    y = np.asarray(y, float); X = np.asarray(X, float); n = len(y)
    brk = np.ones(n, bool) if years is None else np.r_[True, np.diff(np.asarray(years, float)) != 1]
    brk[0] = True
    rho = 0.0

    def tr(rho):
        f = np.sqrt(1 - rho ** 2)
        ys = np.empty(n); Xs = np.empty_like(X)
        for i in range(n):
            if brk[i] if years is not None else i == 0:
                ys[i] = f * y[i]; Xs[i] = f * X[i]
            else:
                ys[i] = y[i] - rho * y[i - 1]; Xs[i] = X[i] - rho * X[i - 1]
        return ys, Xs
    for _ in range(maxit):
        ys, Xs = tr(rho)
        m = sm.OLS(ys, Xs).fit(); e = y - X @ m.params
        ok = ~brk[1:] if years is not None else np.ones(n - 1, bool)
        rn = np.sum((e[1:] * e[:-1])[ok]) / np.sum((e[:-1] ** 2)[ok])
        if abs(rn - rho) < tol:
            rho = rn; break
        rho = rn
    ys, Xs = tr(rho)
    m = sm.OLS(ys, Xs).fit()
    dw = np.sum(np.diff(m.resid) ** 2) / np.sum(m.resid ** 2)
    return m, rho, dw


def apc(years, rate):
    years = np.asarray(years, float); rate = np.asarray(rate, float)
    if (rate <= 0).any() or len(rate) < 8:
        return None
    X = sm.add_constant(years - years.mean()); m, rho, dw = prais(np.log10(rate), X, years=years)
    b, se = m.params[1], m.bse[1]; t = stats.t.ppf(.975, m.df_resid)
    return dict(apc=(10 ** b - 1) * 100, lo=(10 ** (b - t * se) - 1) * 100, hi=(10 ** (b + t * se) - 1) * 100, p=m.pvalues[1], rho=rho, dw=dw, n=len(rate))


def asr(d, col):
    g = d.groupby(['ano', 'grp'])[[col, 'pop']].sum().reset_index()
    g['r'] = g[col] / g['pop'] * 1e5; g['w'] = g.grp.map(W)
    return g.groupby('ano')[['r', 'w']].apply(lambda s: (s.r * s.w).sum() / s.w.sum())


def segfitK(x, y, brks):
    X = np.column_stack([np.ones_like(x), x - x.mean()] + [np.clip(x - b, 0, None) for b in brks])
    m, rho, dw = prais(y, X); return m, rho, dw, X


def joinpoint(years, rate, maxk=2, minseg=4):
    x = np.asarray(years, float); y = np.log10(np.asarray(rate, float)); n = len(x)
    cands = [b for b in x[minseg - 1:n - minseg]]
    m0, _, _ = prais(y, np.column_stack([np.ones_like(x), x - x.mean()]))
    best = {0: ([], np.sum(m0.resid ** 2))}
    for k in range(1, maxk + 1):
        bb = None
        for combo in itertools.combinations(cands, k):
            if k > 1 and min(np.diff(combo)) < minseg - 1:
                continue
            m, _, _, _ = segfitK(x, y, combo); s = np.sum(m.resid ** 2)
            if bb is None or s < bb[1]:
                bb = (list(combo), s)
        best[k] = bb
    bic = {k: n * np.log(v[1] / n) + (2 + 2 * k + 1) * np.log(n) for k, v in best.items()}
    k = min(bic, key=bic.get); brks = best[k][0]
    m, rho, dw, X = segfitK(x, y, brks); t = stats.t.ppf(.975, m.df_resid); V = m.cov_params()
    segs = []; edges = [x[0]] + brks + [x[-1]]
    for i in range(k + 1):
        c = np.zeros(len(m.params)); c[1] = 1; c[2:2 + i] = 1
        b = c @ m.params; se = np.sqrt(c @ V @ c)
        segs.append(dict(start=int(edges[i]), end=int(edges[i + 1]), apc=(10 ** b - 1) * 100, lo=(10 ** (b - t * se) - 1) * 100,
                         hi=(10 ** (b + t * se) - 1) * 100, p=2 * stats.t.sf(abs(b / se), m.df_resid)))
    c = np.zeros(len(m.params)); c[1] = 1
    for i, b_ in enumerate(brks):
        c[2 + i] = (x[-1] - b_) / (x[-1] - x[0])
    b = c @ m.params; se = np.sqrt(c @ V @ c)
    aapc = dict(apc=(10 ** b - 1) * 100, lo=(10 ** (b - t * se) - 1) * 100, hi=(10 ** (b + t * se) - 1) * 100, p=2 * stats.t.sf(abs(b / se), m.df_resid))
    fit = 10 ** (X @ m.params)
    return dict(k=k, brks=[int(b) for b in brks], segs=segs, aapc=aapc, dw=dw, fit=fit)


def its(years, rate, cut=2008):
    y = np.log10(np.asarray(rate, float)); x = np.asarray(years, float) - cut; post = (x >= 0).astype(float)
    m, rho, dw = prais(y, np.column_stack([np.ones_like(x), x, post, post * x]))
    t = stats.t.ppf(.975, m.df_resid); b, se = m.params[2], m.bse[2]
    return dict(pct=(10 ** b - 1) * 100, lo=(10 ** (b - t * se) - 1) * 100, hi=(10 ** (b + t * se) - 1) * 100, p=m.pvalues[2])


df, excl = build(tn, pop)
R = {'excluded': {f'{k[0]}|{k[1]}': int(v) for k, v in excl.items()}}
nat = {}
for oc in ['int', 'obi']:
    for s in ['Both', 'Female', 'Male']:
        d = df if s == 'Both' else df[df.sexo == s]
        r = asr(d, oc)
        j = joinpoint(Y, r.values)
        rr = r.drop([2020, 2021]).loc[2008:]
        nat[(oc, s)] = dict(r=r, j=j, its=its(Y, r.values), p00=apc(np.arange(2000, 2008), r.loc[:2007].values),
                            p08=apc(np.arange(2008, 2025), r.loc[2008:].values), s09=apc(np.arange(2009, 2025), r.loc[2009:].values),
                            sCov=apc(rr.index.values, rr.values), n=int(d[oc].sum()))
cf = df.groupby('ano')[['int', 'obi']].sum(); cf['cfr'] = cf.obi / cf['int'] * 1000
R['cfr_apc08'] = apc(np.arange(2008, 2025), cf.cfr.loc[2008:].values)
rat = nat[('int', 'Female')]['r'] / nat[('int', 'Male')]['r']
for lab, yy in [('ratio08', np.arange(2008, 2025)), ('ratio00', Y)]:
    m, rho, dw = prais(np.log10(rat.loc[yy].values), sm.add_constant(yy - yy.mean())); t = stats.t.ppf(.975, m.df_resid)
    R[lab] = dict(pct=(10 ** m.params[1] - 1) * 100, lo=(10 ** (m.params[1] - t * m.bse[1]) - 1) * 100, hi=(10 ** (m.params[1] + t * m.bse[1]) - 1) * 100, p=m.pvalues[1], mean=rat.loc[yy].mean())
reg = {}
for rg in REGS:
    for s in ['Both', 'Female', 'Male']:
        d = df[df.regiao == rg] if s == 'Both' else df[(df.regiao == rg) & (df.sexo == s)]
        r = asr(d, 'int'); reg[(rg, s)] = dict(r=r, j=joinpoint(Y, r.values), n=int(d['int'].sum()), deaths=int(d['obi'].sum()))
strat = []
for rg in REGS:
    for s in ['Female', 'Male']:
        for g in GR:
            d = df[(df.regiao == rg) & (df.sexo == s) & (df.grp == g)].set_index('ano').sort_index()
            r = (d['int'] / d['pop'] * 1e5).loc[2016:2024]
            a = apc(r.index.values, r.values)
            a = {k_: v_ for k_, v_ in (a or dict(apc=np.nan, lo=np.nan, hi=np.nan, p=np.nan, dw=np.nan)).items() if k_ != 'n'}
            strat.append(dict(reg=rg, sex=s, grp=g, n=int(d.loc[2016:2024, 'int'].sum()), **a))
st = pd.DataFrame(strat); ok = st.p.notna()
st.loc[ok, 'q'] = multipletests(st.loc[ok, 'p'], method='fdr_bh')[1]
st['trend'] = np.where(st.q < 0.05, np.where(st.apc > 0, 'up', 'down'), 'stable'); st.loc[~ok, 'trend'] = '-'
st.to_csv(f'{OUT}/table4_strata.csv', index=False)
T1 = []
for lab, d in [('Brazil', df), ('Female', df[df.sexo == 'Female']), ('Male', df[df.sexo == 'Male'])] + [(rg, df[df.regiao == rg]) for rg in REGS]:
    r = asr(d, 'int'); n = d['int'].sum(); o = d['obi'].sum()
    T1.append(dict(group=lab, hosp=int(n), asr2000=r[2000], asr2008=r[2008], asr2024=r[2024], deaths=int(o), cfr=o / n * 1000))
T1 = pd.DataFrame(T1); T1['pct'] = T1.hosp / T1.hosp[0] * 100
T1.to_csv(f'{OUT}/table1.csv', index=False)
b = df.rename(columns={'grp': 'faixa'})[['ano', 'regiao', 'sexo', 'faixa', 'int', 'obi', 'pop']].sort_values(['regiao', 'sexo', 'faixa', 'ano'])
b[['int', 'obi', 'pop']] = b[['int', 'obi', 'pop']].astype(int)
b.to_csv(f'{OUT}/banco_reextraido_TabNet_SIDRA.csv', index=False)
ser = pd.DataFrame({'year': Y})
for s in ['Both', 'Female', 'Male']:
    d = df if s == 'Both' else df[df.sexo == s]
    g = d.groupby('ano')[['int', 'obi']].sum()
    ser[f'hosp_{s}'] = g['int'].values; ser[f'asr_{s}'] = nat[('int', s)]['r'].values
    ser[f'deaths_{s}'] = g['obi'].values; ser[f'mort_per_million_{s}'] = nat[('obi', s)]['r'].values * 10
ser['cfr_per_1000'] = cf.cfr.values
ser.round(4).to_csv(f'{OUT}/tableS1_national_series.csv', index=False)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, pd.Series):
        return {int(k): float(v) for k, v in o.items()}
    if isinstance(o, np.ndarray):
        return [float(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return float(o)
    return o


R['nat'] = {f'{k[0]}|{k[1]}': v for k, v in nat.items()}
R['reg'] = {f'{k[0]}|{k[1]}': v for k, v in reg.items()}
R['trend_counts'] = st.groupby(['reg', 'sex', 'trend']).size().unstack(fill_value=0).to_dict('index')
json.dump(clean(R), open(f'{OUT}/results.json', 'w'), indent=1)
print('ok', df.shape)
