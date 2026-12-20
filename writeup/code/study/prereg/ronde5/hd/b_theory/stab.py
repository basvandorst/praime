from lf import *
def compose_rev(P):
    e=deg(P); r=0
    for i in range(e+1):
        if P>>i&1: r|=1<<(e-i)
    return r
def shift1(P):
    e=deg(P); r=0; pw=1
    for i in range(e+1):
        if P>>i&1: r^=pw
        pw=pw^(pw<<1)
    return r
def orbit(P):
    seen={P}; todo=[P]
    while todo:
        x=todo.pop()
        for y in (compose_rev(x),shift1(x)):
            if y not in seen: seen.add(y); todo.append(y)
    return seen
def stabinfo(P):
    r=compose_rev(P); s=shift1(P); rs=compose_rev(shift1(compose_rev(P)))
    tags=[]
    if r==P: tags.append("rho")
    if s==P: tags.append("sig")
    if rs==P: tags.append("tau")
    return tags
