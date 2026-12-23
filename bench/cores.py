import sys,time,zlib,os,numpy as np
from oceanmeshstudio import parallel as par, geodata as G, regular as RG, meshgen as MG
from oceanmeshstudio.crs import CRS
from oceanmeshstudio.domain import Domain, Nest
from oceanmeshstudio.edgefx import SizeOptions, build_size
label,nodes,its=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
t=np.linspace(0,2*np.pi,40_000,endpoint=False); k=np.arange(2,400); rng=np.random.default_rng(3)
r=1.2*(1+((0.5/k)[:,None]*np.cos(k[:,None]*t+rng.uniform(0,6.28,len(k))[:,None])).sum(0)*.35)
land=G.LineLayer("land","",CRS.geographic(),[np.c_[-70+r*np.cos(t),38+.8*r*np.sin(t)]],[True]); h0=1000.*(60_000/nodes)**.5
box=np.array([[-74,34.5],[-66,34.5],[-66,41.5],[-74,41.5]])
if __name__=='__main__':
    print(label,'cores here',par.available(),sys.platform,flush=True)
    base=None
    for c in [int(x) for x in sys.argv[4:]]:
        par.set_cores(c); T=[time.perf_counter()]
        D=Domain([Nest("trial",outline=[box],shorelines=[land],h0=h0,size=SizeOptions(dis=.06,max_el=6*h0,g=.15))]); T.append(time.perf_counter())
        S=build_size(D); T.append(time.perf_counter())
        m=MG.generate(D,S,itmax=its,init="lattice",qual_tol=1.0); T.append(time.perf_counter())
        x,i=RG.finish(m,D,S,60); T.append(time.perf_counter())
        d=np.diff(T); base=d if base is None else base; tot=lambda a:np.r_[a,a.sum()]
        print(f"{label} {c} cores {m.n_nodes} nodes | domain %.1f sizes %.1f generate %.1f evening %.1f total %.1f"%tuple(tot(d)),"| speed-up "+" ".join("%.2f"%v for v in tot(base)/tot(d)),zlib.crc32(m.xy.tobytes()),zlib.crc32(x.xy.tobytes()),"six %.4f q %.4f"%(i['six_after'],i['quality_after']),flush=True)
