# Figures for "All solutions of Brahmagupta's three-square problem".
import pathlib, math
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import isqrt
INK="#103449"; TEAL="#006862"; AMBER="#c2780a"; SOFT="#6b7f8e"
plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"axes.edgecolor":INK,"axes.labelcolor":INK,
 "xtick.color":INK,"ytick.color":INK,"axes.spines.top":False,"axes.spines.right":False})
out=pathlib.Path(__file__).parent
sq=lambda n: n>=0 and isqrt(n)**2==n
sols=[(x,y) for x in range(2,1501) for y in range(1,x) if sq(x+y) and sq(x-y) and sq(x*y+1)]
# which come from the three polynomial families of Theorem 6: x=T^2+u^2, y=2Tu
fam={}
for T in range(1,40):
    fams=[("2P: u = T^5/2",T**5//2 if T%2==0 else 0)]
    for name,u in fams+[("P+Q: u = 2(T−1)(T²−T+1)",2*(T-1)*(T*T-T+1)),("P−Q: u = 2(T+1)(T²+T+1)",2*(T+1)*(T*T+T+1))]:
        if u>0: fam[(max(T*T+u*u,2*T*u),min(T*T+u*u,2*T*u))]=name
fig,ax=plt.subplots(figsize=(7.5,4.5),dpi=160)
for x,y in sols:
    hit=(x,y) in fam
    ax.plot(x,y,"o",ms=9,color=TEAL if hit else INK)
    off=(8,-16) if (x,y)==(145,24) else (6,6)
    ax.annotate(f"({x}, {y})",(x,y),xytext=off,textcoords="offset points",fontsize=8.5,color=TEAL if hit else INK)
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_xlim(0,1650); ax.set_ylim(-90,1350)
ax.set_title("All solutions with x ≤ 1500 of x+y = □, x−y = □, xy+1 = □",loc="left",fontsize=11,fontweight="bold")
ax.text(20,1130,"teal: given by one of the three polynomial\nfamilies of Theorem 6 at a whole number T",fontsize=8.5,color=TEAL)
fig.tight_layout(); fig.savefig(out/"fig1_solutions.png"); plt.close(fig)

# Figure 2: the family from P+Q
fig,ax=plt.subplots(figsize=(8,3.0),dpi=160); ax.axis("off")
rows=[]
for T in range(2,6):
    u=2*(T-1)*(T*T-T+1); x,y=T*T+u*u,2*T*u
    rows.append((T,u,x,y,isqrt(x+y),isqrt(x-y),isqrt(x*y+1)))
cols=["T","u","x","y","√(x+y)","√(x−y)","√(xy+1)"]
tb=ax.table(cellText=[[str(v) for v in r] for r in rows],colLabels=cols,loc="center",cellLoc="center")
tb.auto_set_font_size(False); tb.set_fontsize(10); tb.scale(1,1.5)
for (r,c),cell in tb.get_celld().items():
    cell.set_edgecolor("#B8CFD3")
    if r==0: cell.set_text_props(color="white",fontweight="bold"); cell.set_facecolor(INK)
    elif rows[r-1][0]==3: cell.set_facecolor("#EAF6F3"); cell.set_text_props(color=TEAL,fontweight="bold")
ax.set_title("One family gives Brahmagupta's (40, 24) at T = 2\nand Choudhry's missed (793, 168) at T = 3",fontsize=10.5,loc="left",fontweight="bold")
fig.tight_layout(); fig.savefig(out/"fig2_family.png"); plt.close(fig)
print(sols)
