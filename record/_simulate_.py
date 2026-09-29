# -*- coding: utf-8 -*-
"""
==============================================================================
 Figure S1 | Simulate-only donut  (23 sub-datasets, Arial, vector output)
 v11 (on v9): thin outer bracket arcs SHRUNKEN and placed INSIDE the labels
   - labels        : stay at R1[1]+0.045 (=0.705)  -- UNCHANGED
   - bracket arcs  : moved from 0.775 (outside labels) to 0.690
                     (between the data ring and the labels)
   layer order now: data ring (0.42-0.66) -> thin arcs (0.690) ->
                    labels (0.705 ->)
   everything else identical to v9 (all-radial cell numbers, etc.)
==============================================================================
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Patch
from matplotlib.colors import LinearSegmentedColormap

mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial'],
                     'font.size':7,'pdf.fonttype':42,'ps.fonttype':42})

# ---------------- 23 Simulate sub-datasets ----------------
rows = [('0',1981,0,'2'),('0',2771,0,'3'),('0',4801,0,'4'),('0',5591,0,'5'),
        ('0',5887,0,'6'),
        ('0.1',5885,1,'6'),('0.2',5873,1,'6'),('0.3',5828,1,'6'),
        ('0.4',5646,1,'6'),('0.5',5891,1,'6'),('0.6',5763,1,'6'),
        ('0.7',5664,1,'6'),('0.8',5852,1,'6'),('0.9',5360,1,'6'),
        ('100', 489,2,'6'),('500', 2965,2,'6'),('1000', 5904,2,'6'),
        ('1500', 8891,2,'6'),('2000',11714,2,'6'),('2500',14597,2,'6'),
        ('3000',17640,2,'6'),('4000',23387,2,'6'),('5000',29078,2,'6')]
cells = np.array([r[1] for r in rows], float)
TOT   = cells.sum()

gcol = {0:'#0072B2', 1:'#009E73', 2:'#D55E00'}
glab = {0:'Noise = 0  (outer label = type number)',
        1:'Noise 0.1–0.9',
        2:'Depth 100–5000 number/cell'}
gkey = {0:'2 → 6 types', 1:'noise 0.1 → 0.9', 2:'100 → 5000/cell'}

rgb   = lambda c: np.array(mpl.colors.to_rgb(c))
shade = lambda c,f: tuple(rgb(c)*f+(1-f)*np.ones(3))
lum   = lambda c: 0.299*c[0]+0.587*c[1]+0.114*c[2]
gmap  = {g: LinearSegmentedColormap.from_list(
             f'g{g}', [shade(c,0.55), shade(c,0.95)]) for g,c in gcol.items()}

def radial_text(ax, r, txt, deg, **kw):
    tr = (mpl.transforms.Affine2D().rotate_deg_around(0, 0, deg) + ax.transData)
    ax.text(r, 0, txt, rotation=deg, rotation_mode='anchor',
            ha='left', va='center', transform=tr, **kw)

# ---------------- figure ----------------
fig, ax = plt.subplots(figsize=(7.2,7.0))
fig.subplots_adjust(left=0.03,right=0.97,top=0.97,bottom=0.19)
ax.set(aspect='equal'); ax.axis('off')
ax.set_xlim(-1.58,1.58); ax.set_ylim(-1.58,1.53)

R1 = (0.42,0.66)                       # data ring
start, gap = 90.0, 0.55
spans = (360-gap*len(rows))*cells/TOT

# ---- outer geometry ----
RLAB = R1[1] + 0.045                   # labels: UNCHANGED (0.705)
RARC = R1[1] + 0.030                   # thin arcs BETWEEN ring and labels (0.690)

# shade ramp within each group
grp_rows = {}
for r in rows: grp_rows.setdefault(r[2], []).append(r)
sk_of = {}
for g, rs in grp_rows.items():
    for k, r in enumerate(rs):
        sk_of[id(r)] = np.linspace(0.55, 0.95, len(rs))[k]

# group angular ranges (bracket arcs)
grp_rng = {}
ang = start
for i,r in enumerate(rows):
    a0,a1 = ang-spans[i], ang
    lo,hi = grp_rng.get(r[2],(a1,a0))
    grp_rng[r[2]] = (min(lo,a0), max(hi,a1))
    ang -= (spans[i]+gap)

# ---------------- draw ----------------
ang = start
for i,(lab,c,g,ntype) in enumerate(rows):
    sp    = spans[i]
    col0  = gcol[g]
    col   = shade(col0, sk_of[id(rows[i])])
    a0,a1 = ang-sp, ang
    m  = (a0+a1)/2

    # ---- data ring ----
    ax.add_patch(Wedge((0,0),R1[1],a0,a1,width=R1[1]-R1[0],facecolor=col,
                       edgecolor='white',lw=0.9))

    # ---- cell number: radial, perpendicular to the circle ----
    txtc = 'white' if lum(col) < 0.45 else '#1A1A1A'
    radial_text(ax, R1[0]+0.015, f'{int(c):,}', m,
                fontsize=4.8, fontweight='bold', color=txtc)

    # ---- outer label: attribute, UNCHANGED position (outside the arc) ----
    head = ntype if g == 0 else lab
    radial_text(ax, RLAB, head, m, fontsize=5.6, fontweight='bold',
                color=tuple(rgb(col0)*0.70))
    ang -= (sp+gap)

# ---- bracket arcs: smaller, INSIDE the labels ----
for g,(lo,hi) in grp_rng.items():
    th = np.linspace(np.radians(lo), np.radians(hi), 60)
    ax.plot(RARC*np.cos(th), RARC*np.sin(th), lw=1.2, color=gcol[g],
            solid_capstyle='round')

# ---------------- centre ----------------
ax.text(0,0.06,f'{int(TOT):,}',ha='center',va='center',
        fontsize=13.5,fontweight='bold',color='#1A1A1A')
ax.text(0,-0.10,'Simulate cells\n(23 datasets)',ha='center',va='center',
        fontsize=6.2,color='0.40',linespacing=1.3)

# ============ legend: group hue + within-group shade keys ============
handles = [Patch(facecolor=gcol[g], edgecolor='none', label=glab[g])
           for g in (0,1,2)]
fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False,
           fontsize=6.5, handlelength=1.2, handleheight=1.0,
           columnspacing=1.6, bbox_to_anchor=(0.5, 0.105))
key_y = 0.062
for k,g in enumerate((0,1,2)):
    x0 = 0.16 + k*0.27
    gax = fig.add_axes([x0, key_y, 0.10, 0.016])
    gax.imshow(np.linspace(0,1,256)[None,:], aspect='auto',
               cmap=gmap[g]); gax.set_xticks([]); gax.set_yticks([])
    for s in gax.spines.values(): s.set_visible(False)
    fig.text(x0-0.012, key_y+0.008, gkey[g], ha='right', va='center',
             fontsize=5.6, color=tuple(rgb(gcol[g])*0.70), fontweight='bold')
fig.text(0.16, key_y-0.024,
         'Ring shade: light = first dataset of the sweep, dark = last',
         ha='left', va='center', fontsize=5.6, color='0.40')

fig.text(0.5,0.155,'Angle ∝ cell number',ha='center',fontsize=6.2,color='0.35')

fig.savefig('/mnt/data/Figure1S_simulate_rings_v11.png', dpi=450,
            facecolor='white')
fig.savefig('/mnt/data/Figure1S_simulate_rings_v11.pdf', facecolor='white')

# ---- self-check: layer order & clearances ----
print(f'Total={int(TOT):,}   sectors={len(rows)}')
print(f'data ring outer edge : {R1[1]:.3f}')
print(f'thin bracket arcs    : {RARC:.3f}   '
      f'(gap to ring  {RARC-R1[1]:.3f})')
print(f'labels start         : {RLAB:.3f}   '
      f'(gap to arc   {RLAB-RARC:.3f})  -> labels OUTSIDE the arc '
      f'{"OK" if RLAB > RARC else "WRONG"}')
