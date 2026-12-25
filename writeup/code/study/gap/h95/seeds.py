import model95, sys, json
for sd in (7, 1):
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        model95.main(100000, 600, seed=sd)
    d = json.loads(buf.getvalue()); print(sd, d['delta_model'], d['byK']['16'])
