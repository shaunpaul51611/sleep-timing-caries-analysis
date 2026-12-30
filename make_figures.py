"""Draws Figures 1 to 4 from the result files written by nhanes_survey_analysis.R.
Usage: python make_figures.py   (run in the folder that holds the nhanes_R_*.csv files)"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 9,
    'axes.labelsize': 9, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 8, 'legend.frameon': False,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .8, 'savefig.dpi': 400, 'savefig.bbox': 'tight'})
DARK, MID, PALE = '#1F4E79', '#5B8DB8', '#A9C1D9'
res, curve = pd.read_csv('nhanes_R_results.csv'), pd.read_csv('nhanes_R_curves.csv')
flow, prev, hist = pd.read_csv('nhanes_R_flow.csv').n.tolist(), pd.read_csv('nhanes_R_prevalence.csv').set_index('estimate'), pd.read_csv('nhanes_R_histogram.csv')
def letter(ax, s): ax.text(-.18, 1.03, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom')

# Figure 1: selection of the analytic sample
fig, ax = plt.subplots(figsize=(6.3, 4.9)); ax.set_xlim(0, 10); ax.set_ylim(0, 10.2); ax.axis('off')
main = ['NHANES 2017 to March 2020 participants', 'Aged 20 to 39 years', 'Examined in the mobile examination center', 'Complete dentition examination',
        'At least one natural permanent tooth', 'Valid weekday and weekend sleep times', 'Analytic sample']
out = ['Outside age range', 'Interviewed only', 'Examination partial or not done', 'No natural permanent tooth', 'Sleep or wake time missing\nor suppressed', 'Missing education, smoking or\ndental visit data']
ys = np.linspace(9.7, .5, 7); arrow = dict(arrowstyle='-|>', color='#333', lw=.9)
for i, y in enumerate(ys):
    ax.text(2.9, y, f'{main[i]}\nn = {flow[i]:,}', ha='center', va='center', fontsize=8, bbox=dict(boxstyle='square,pad=0.35', fc='#E8EEF5' if i == 6 else 'white', ec='#333', lw=.9))
    if i < 6:
        m = (y + ys[i+1]) / 2
        ax.annotate('', (2.9, ys[i+1] + .5), (2.9, y - .5), arrowprops=arrow); ax.annotate('', (6, m), (2.9, m), arrowprops=arrow)
        ax.text(6.1, m, f'{out[i]}, n = {flow[i] - flow[i+1]:,}', va='center', fontsize=8)
fig.savefig('Figure_1.png'); plt.close(fig)

# Figure 2: distribution of the difference (last bar = 6 hours or more) and prevalence by category
fig, (a, b) = plt.subplots(1, 2, figsize=(6.5, 3), gridspec_kw=dict(width_ratios=[1.35, 1]), layout='constrained')
for x, p in zip(hist.start_hour, hist.weighted_pct):
    a.bar(x + (.25 if x < 6 else .55), p, width=.46, color=PALE if x < 1 else MID if x < 2 else DARK, ec='#333', lw=.5)
a.set_xticks([0, 1, 2, 3, 4, 5, 6, 6.55], ['0', '1', '2', '3', '4', '5', '', '≥6']); a.set_ylim(0, 23)
a.set_xlabel('Weekday to weekend midpoint difference (hours)'); a.set_ylabel('Weighted share of adults (%)')
for i, (k, l, c) in enumerate([('<1', '<1 h', PALE), ('1-<2', '1 to <2 h', MID), ('>=2', '≥2 h', DARK)]):
    q = prev.loc[f'Untreated caries, {k} h']
    b.bar(i, q.pct, color=c, ec='#333', lw=.5, width=.62); b.errorbar(i, q.pct, [[q.pct - q.lo], [q.hi - q.pct]], color='black', capsize=3, lw=1)
b.set_xticks(range(3), [f"{l}\n(n = {int(prev.loc[f'Untreated caries, {k} h'].n)})" for k, l in [('<1', '<1 h'), ('1-<2', '1 to <2 h'), ('>=2', '≥2 h')]])
b.set_ylabel('Untreated caries (%)'); b.set_xlabel('Midpoint difference'); b.set_ylim(0, 36); letter(a, 'A'); letter(b, 'B')
fig.savefig('Figure_2.png'); plt.close(fig)

# Figure 3: adjusted prevalence ratios per hour
get = lambda m, t='sj': res[(res.model == m) & (res.term == t)].iloc[0]
rows = ['Main hourly analysis', ('Model 3, all participants', 'pr3'), 'Sensitivity', ('Excluding evening, night and variable schedules', 'noshift'), ('Excluding differences above 6 h', 'le6'),
    ('Ages 20 to 34 years only', 'age34'), ('Excluding missing income data', 'pirobs'), ('Adding sugar and energy intake (dietary weight)', 'diet'), ('Excluding people with unassessable teeth', 'noY'), ('Counting root tips as untreated caries', 'root'),
    ('Difference in sleep onset time', 'onset', 'onset'), ('Difference in wake time', 'wake', 'wake'), 'Exploratory subgroups', ('Men', 'men'), ('Women', 'women'),
    ('Sleep <7 h per night', 'short'), ('Sleep ≥7 h per night', 'long'), ('Income ratio <1.3', 'poor'), ('Income ratio ≥1.3', 'nonpoor')]
fig, ax = plt.subplots(figsize=(6.4, 5.1), layout='constrained'); y, pos, lab, head = 0, [], [], []
for r in rows:
    if isinstance(r, str):
        y -= .35 if y < 0 else 0; head.append(len(pos))
    else:
        q, main_row = get(*r[1:]), r[1] == 'pr3'; c = DARK if main_row else '#4D4D4D'
        ax.plot([q.lo, q.hi], [y, y], color=c, lw=2 if main_row else 1.2); ax.plot(q.ratio, y, 'D' if main_row else 'o', color=c, ms=6 if main_row else 4.5)
        ax.text(1.195, y, f'{q.n:,}', va='center', ha='right', fontsize=8); ax.text(1.21, y, f'{q.ratio:.2f} ({q.lo:.2f}, {q.hi:.2f})', va='center', fontsize=8)
    pos.append(y); lab.append(r if isinstance(r, str) else r[0]); y -= 1
ax.set_xscale('log'); ax.set_xlim(.945, 1.31); ax.set_ylim(y + .3, .8); ax.axvline(1, color='#333', lw=.8, ls='--', ymax=.95)
ax.set_yticks(pos, lab); ax.tick_params(axis='y', length=0, labelsize=8)
for i in head: ax.get_yticklabels()[i].set_fontweight('bold')
ax.text(1.195, 0, 'n', ha='right', va='center', fontsize=8, weight='bold'); ax.text(1.21, 0, 'PR (95% CI)', va='center', fontsize=8, weight='bold')
ax.set_xticks([.95, 1, 1.05, 1.1, 1.15], ['0.95', '1.00', '1.05', '1.10', '1.15']); ax.minorticks_off(); ax.set_xlabel('Adjusted prevalence ratio per hour (log scale)', loc='left')
fig.savefig('Figure_3.png'); plt.close(fig)

# Figure 4: shape of the association
fig, (a, b) = plt.subplots(1, 2, figsize=(6.4, 3.1), layout='constrained', gridspec_kw=dict(width_ratios=[1, 1.15]))
five = res[res.model == '5 groups']; h = hist.set_index('start_hour').n
size = [h.loc[lo:hi].sum() for lo, hi in [(0, .5), (1, 1.5), (2, 2.5), (3, 3.5), (4, 6)]]
for i, (r, lo, hi) in enumerate([(1, 1, 1)] + list(zip(five.ratio, five.lo, five.hi))):
    a.plot([i, i], [lo, hi], color=DARK, lw=1.4); a.plot(i, r, 'o', ms=5.5, color=DARK, mfc='white' if i == 0 else DARK)
a.set_xlim(-.5, 4.5); a.set_xticks(range(5), [f'{l}\n{n}' for l, n in zip(['<1', '1 to <2', '2 to <3', '3 to <4', '≥4'], size)])
a.set_xlabel('Midpoint difference (hours), with n'); a.set_ylabel('Adjusted prevalence ratio (log scale)')
b.fill_between(curve.hours, curve.spline_lo, curve.spline_hi, color=PALE, alpha=.6, lw=0); b.plot(curve.hours, curve.spline, color=DARK, lw=1.8, label='Flexible curve (spline)')
b.plot(curve.hours, curve.linear, color='#B35806', lw=1.6, ls='--', label='Hourly model'); b.set_xlim(0, 8); b.set_xlabel('Midpoint difference (hours)'); b.legend(loc='upper left')
for q in (a, b):
    q.axhline(1, color='#333', lw=.8, ls='--', zorder=0); q.set_yscale('log'); q.set_ylim(.6, 2.4); q.set_yticks([.6, .8, 1, 1.5, 2], ['0.6', '0.8', '1.0', '1.5', '2.0']); q.minorticks_off()
letter(a, 'A'); letter(b, 'B'); fig.savefig('Figure_4.png'); plt.close(fig)
