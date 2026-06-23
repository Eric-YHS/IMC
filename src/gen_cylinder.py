# generate a closed cylinder (radius 1, height 2, caps included)
import math
n=32  # slices
m=10  # vertical rings (including caps: bottom cap ring, side rings, top cap ring)
# actually side uses m+1 vertical positions; caps add one center vertex each
verts=[]
faces=[]
# side vertices: y from -1 to 1, m+1 rings
for i in range(m+1):
    y=-1.0+2.0*i/m
    for j in range(n):
        th=2*math.pi*j/n
        verts.append((math.cos(th), y, math.sin(th)))
# top cap center vertex
vc_top=len(verts)
verts.append((0.0,1.0,0.0))
# bottom cap center vertex
vc_bot=len(verts)
verts.append((0.0,-1.0,0.0))
# side faces
for i in range(m):
    for j in range(n):
        i0=i*n+j
        i1=i*n+((j+1)%n)
        i2=(i+1)*n+((j+1)%n)
        i3=(i+1)*n+j
        faces.append((i0+1,i3+1,i2+1))
        faces.append((i0+1,i2+1,i1+1))
# top cap faces: boundary ring is i=m
for j in range(n):
    j1=(j+1)%n
    a=m*n+j
    b=m*n+j1
    faces.append((vc_top+1,b+1,a+1))
# bottom cap faces: boundary ring is i=0
for j in range(n):
    j1=(j+1)%n
    a=j
    b=j1
    faces.append((vc_bot+1,a+1,b+1))
print(len(verts),len(faces))
for v in verts: print('v',*v)
for f in faces: print('f',*f)
