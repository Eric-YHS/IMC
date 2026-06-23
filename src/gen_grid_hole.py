# generate a closed annular washer (grid with a hole, extruded to a thin shell)
import math
m=64      # angular segments
r_in=0.3
r_out=1.0
t=0.05    # half-thickness

verts=[]
faces=[]

def idx(ring, j):
    return 4*j + ring

for j in range(m):
    th=2*math.pi*j/m
    c=math.cos(th); s=math.sin(th)
    verts.append((r_out*c, r_out*s, t))   # 0 top outer
    verts.append((r_in*c, r_in*s, t))     # 1 top inner
    verts.append((r_out*c, r_out*s, -t))  # 2 bottom outer
    verts.append((r_in*c, r_in*s, -t))    # 3 bottom inner

for j in range(m):
    j1=(j+1)%m
    O0=idx(0,j); O1=idx(0,j1)
    I0=idx(1,j); I1=idx(1,j1)
    Bo0=idx(2,j); Bo1=idx(2,j1)
    Bi0=idx(3,j); Bi1=idx(3,j1)

    # top annulus
    faces.append((O0+1,I0+1,I1+1))
    faces.append((O0+1,I1+1,O1+1))
    # bottom annulus
    faces.append((Bo0+1,Bi1+1,Bi0+1))
    faces.append((Bo0+1,Bo1+1,Bi1+1))
    # outer side wall
    faces.append((O0+1,Bo0+1,Bo1+1))
    faces.append((O0+1,Bo1+1,O1+1))
    # inner side wall
    faces.append((I0+1,I1+1,Bi1+1))
    faces.append((I0+1,Bi1+1,Bi0+1))

print(len(verts),len(faces))
for v in verts: print('v',*v)
for f in faces: print('f',*f)
