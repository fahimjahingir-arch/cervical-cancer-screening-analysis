"""Independent Python check of every number reported from R/analysis.R."""
import sys, numpy as np, pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio
import statsmodels.formula.api as smf

d = pd.read_csv(sys.argv[1], na_values=['?'])
print('n =', len(d), 'biopsy+ =', int(d.Biopsy.sum()))
pos, neg = d[d.Biopsy == 1], d[d.Biopsy == 0]
for t in ['Hinselmann', 'Schiller', 'Citology']:
    k = int(pos[t].sum()); ci = stats.binomtest(k, len(pos)).proportion_ci(method='exact')
    s = int((neg[t] == 0).sum()); ci2 = stats.binomtest(s, len(neg)).proportion_ci(method='exact')
    print(f'{t}: sens {k}/{len(pos)}={k/len(pos):.3f} ({ci.low:.3f}-{ci.high:.3f}); spec {s}/{len(neg)}={s/len(neg):.3f} ({ci2.low:.3f}-{ci2.high:.3f})')
a = int(((pos.Citology == 1) & (pos.Schiller == 1)).sum()); b = int(((pos.Citology == 1) & (pos.Schiller == 0)).sum())
c = int(((pos.Citology == 0) & (pos.Schiller == 1)).sum()); dd = int(((pos.Citology == 0) & (pos.Schiller == 0)).sum())
print('2x2 a,b,c,d =', a, b, c, dd)
def wil(x, n, z=1.959964):
    p = x/n; m = (p + z*z/(2*n))/(1+z*z/n); h = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n))/(1+z*z/n); return m-h, m+h
n = a+b+c+dd; p1, p2 = (a+b)/n, (a+c)/n; l1, u1 = wil(a+b, n); l2, u2 = wil(a+c, n)
phi = (a*dd - b*c)/np.sqrt((a+b)*(c+dd)*(a+c)*(b+dd))
dl = p1-p2
print(f'diff {dl:.3f} ({dl-np.sqrt((p1-l1)**2-2*phi*(p1-l1)*(u2-p2)+(u2-p2)**2):.3f} to {dl+np.sqrt((p2-l2)**2-2*phi*(p2-l2)*(u1-p1)+(u1-p1)**2):.3f})')
print(f'exact McNemar p = {stats.binomtest(b, b+c, 0.5).pvalue:.3e}')

skip = d['Hormonal Contraceptives'].isna() | d['STDs'].isna()
for name, m in [('answered', ~skip), ('skipped', skip)]:
    k, nn = int(d.Biopsy[m].sum()), int(m.sum()); ci = stats.binomtest(k, nn).proportion_ci(method='exact')
    print(f'{name}: {k}/{nn} = {k/nn:.4f} ({ci.low:.4f}-{ci.high:.4f})')
tab = [[int(d.Biopsy[skip].sum()), int((1-d.Biopsy[skip]).sum())], [int(d.Biopsy[~skip].sum()), int((1-d.Biopsy[~skip]).sum())]]
r = odds_ratio(tab, kind='conditional'); ci = r.confidence_interval()
print(f'OR {r.statistic:.3f} ({ci.low:.3f}-{ci.high:.3f}), Fisher p = {stats.fisher_exact(tab)[1]:.4f}')
print(f'Wilcoxon (Mann-Whitney) p = {stats.mannwhitneyu(d.Age[~skip], d.Age[skip]).pvalue:.2e}')

x = d[['STDs', 'Age', 'Number of sexual partners', 'Biopsy']].dropna()
x.columns = ['std', 'age', 'partners', 'bx']
print('RQ3 n =', len(x), 'events =', int(x.bx.sum()))
f = smf.logit('bx ~ std + age + partners', x).fit(disp=0)
print(pd.DataFrame({'OR': np.exp(f.params), 'lo(Wald)': np.exp(f.conf_int()[0]), 'hi(Wald)': np.exp(f.conf_int()[1]), 'p': f.pvalues}).round(4))
f2 = smf.logit('bx ~ std + cr(age, df=4) + partners', x).fit(disp=0)
f3 = smf.logit('bx ~ std + age + cr(partners, df=4)', x).fit(disp=0)
for nm, ff in [('age', f2), ('partners', f3)]:
    lr = 2*(ff.llf - f.llf); dfd = ff.df_model - f.df_model
    print(f'linearity LRT {nm}: chi2 {lr:.2f}, df {dfd:.0f}, p {stats.chi2.sf(lr, dfd):.3f}')
