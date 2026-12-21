import sys, importlib.util
spec = importlib.util.spec_from_file_location("g", "/tmp/claude-1000/s/662554569506/scratchpad/gnfs3_diag.py")
g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
N = int(sys.argv[1]); Br=int(sys.argv[2]); Ba=int(sys.argv[3]); A=int(sys.argv[4])
print(f"--- params Br={Br} Ba={Ba} A_max={A}")
r = g.gnfs_degree3_factor(N, Br=Br, Ba=Ba, A_max=A)
print("resultaat:", r)
