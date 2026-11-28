"""Figure 10: shaped-damage evaluation, from damage_results.csv (standard matplotlib)."""
import csv, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(here, 'damage_results.csv'))))
f = lambda r, k: 100 * float(r[k])
cl = [r for r in rows if r['family'] == 'C cluster']
ks = [int(r['damage'].split(',')[1].split()[0]) for r in cl]
st = [r for r in rows if r['family'] in ('A scratch', 'B delamination')]
C_DR, C_PROD, C_RS = '#1f77b4', '#2ca02c', '#d62728'
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={'width_ratios': [1.05, 1.25]})
# (a) connected clusters
ax1.fill_between(ks, [f(r, 'dr_min') for r in cl], [f(r, 'dr_max') for r in cl], color=C_DR, alpha=0.2, label='3D-DR, range over 504 templates')
ax1.plot(ks, [f(r, 'dr_mean') for r in cl], 'o-', color=C_DR, label='3D-DR code (18 + 9, rate 2/3)')
ax1.plot(ks, [f(r, 'prod') for r in cl], 's--', color=C_PROD, label='3-D product [3,2]$^3$ (8 + 19, rate 8/27)')
ax1.plot(ks, [f(r, 'rs') for r in cl], '^:', color=C_RS, label='RS [27,18] (18 + 9, rate 2/3)')
ax1.set_xlabel('size k of a connected cluster of erased cells'); ax1.set_ylabel('decodable fraction (%)')
ax1.set_xticks(ks); ax1.set_ylim(-3, 103); ax1.grid(alpha=0.3); ax1.legend(fontsize=7.5, loc='lower left', bbox_to_anchor=(0.0, 0.0))
ax1.set_title('(a) connected clusters (10,000 samples per k)', fontsize=10)
# (b) structured patterns
labels = [r['damage'] + ' [' + r['cells'] + ']' for r in st]
y = range(len(st)); h = 0.26
ax2.barh([i + h for i in y], [f(r, 'dr_mean') for r in st], h, color=C_DR, label='3D-DR code')
ax2.barh(list(y), [f(r, 'prod') for r in st], h, color=C_PROD, label='3-D product code')
ax2.barh([i - h for i in y], [f(r, 'rs') for r in st], h, color=C_RS, label='RS [27,18]')
ax2.set_yticks(list(y)); ax2.set_yticklabels(labels, fontsize=8); ax2.invert_yaxis()
ax2.set_xlim(0, 105); ax2.set_xlabel('decodable fraction (%), all placements'); ax2.grid(axis='x', alpha=0.3)
ax2.legend(fontsize=8, loc='lower right'); ax2.set_title('(b) scratches and delamination (exhaustive)', fontsize=10)
for i, r in enumerate(st):
    for off, key in ((h, 'dr_mean'), (0, 'prod'), (-h, 'rs')):
        v = f(r, key); ax2.text(min(v, 100) + 1, i + off, '%.0f' % v, va='center', fontsize=7)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(os.path.join(here, 'Figure_10_damage.' + ext), dpi=600 if ext == 'png' else None, bbox_inches='tight')
print('saved Figure_10_damage.png/.pdf')
