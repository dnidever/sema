"""Figure: Sun solutions from subsets of the spectra (numbers from the joint_w25_it4_* fits, typed in). usage: plot_sun_subsets.py OUT.png"""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, sys
nodes=np.array([-4,-3,-2.5,-2,-1.5,-1,-0.5,0,0.5])
it4=np.array([-256.5,-274.5,-205.2,-45.8,111.4,125.9,117.1,201.3,-184.8])
gl=np.array([4312,4540,4648,4755,4884,5093,5485,6246,7668]); marcs=np.array([4260,4484,4594,4708,4847,5065,5459,6208,7580])
V={"all 14 μ + flux + LD (adopted joint)":([-15.3,1.3,10.5,4.7,-0.5,-1.4,-7.1,8.5,-21.2],[29.3,26.6,29.1,27.9,27.4,27.0,26.3,33.9,51.4],"k","o"),
   "disk centre μ ≥ 0.90 + LD":([351.0,225.3,112.0,23.1,-38.0,-77.0,-102.7,-113.6,-96.3],[113.5,77.2,45.4,24.9,29.9,45.6,58.5,69.7,83.5],"C0","s"),
   "limb μ ≤ 0.50 + LD":([132.1,79.2,37.7,14.4,9.5,9.2,1.1,7.9,35.7],[36.5,28.7,26.9,28.6,30.2,30.5,33.0,43.4,59.6],"C3","^"),
   "flux + LD":([185.0,109.9,43.0,-9.2,-47.1,-77.7,-105.7,-121.6,-111.9],[106.8,75.4,45.8,23.3,25.7,42.1,54.8,64.9,78.0],"C2","D")}
fig,ax=plt.subplots(figsize=(7,4.6)); ax.axhline(0,color="0.6",lw=.8)
ax.plot(nodes,marcs-gl,"--",color="0.5",label="MARCS 5750/4.5 − GiantLayers")
for k,(d,e,c,m) in V.items():
    ax.errorbar(nodes+0.03*list(V).index(k),it4+np.array(d),e,fmt=m+"-",color=c,ms=4,capsize=2,lw=1,label=k)
ax.set_xlabel(r"log $\tau_R$"); ax.set_ylabel("fitted T − GiantLayers (K)"); ax.set_title("Sun: which spectra drive the solution (1D LTE)")
ax.legend(frameon=False,fontsize=8,loc="lower left"); ax.set_ylim(-600,450); fig.tight_layout(); fig.savefig(sys.argv[1],dpi=140)
for k,(d,e,c,m) in V.items(): print(f"{k:40s}", np.round(it4+np.array(d)).astype(int))
