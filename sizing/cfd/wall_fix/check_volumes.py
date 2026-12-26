import sys
sys.path[:0]=["/workspace/mr02/work/sizing/injector","/workspace/mr02/work/sizing"]
from cfd import wall_fix_post as P
d=P.analyse(P.case_path("medium"),P.FIXED)
print({k:d[k] for k in ["clearance_mm","liquid_beyond_wall_pct","side_boundary_liquid_cells"]})
