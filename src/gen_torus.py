# generate a torus (major radius 1, minor radius 0.4)
import math
n=32  # major segments
m=16  # minor segments
R=1.0
r=0.4
verts=[]
faces=[]
for i in range(n):
    u=2*math.pi*i/n
    cu=math.cos(u); su=math.sin(u)
    for j in range(m):
        v=2*math.pi*j/m
        cv=math.cos(v); sv=math.sin(v)
        verts.append(((R+r*cv)*cu, (R+r*cv)*su, r*sv))
for i in range(n):
    i1=(i+1)%n
    for j in range(m):
        j1=(j+1)%m
        a=i*m+j
        b=i1*m+j
        c=i1*m+j1
        d=i*m+j1
        faces.append((a+1,b+1,c+1))
        faces.append((a+1,c+1,d+1))
print(len(verts),len(faces))
for v in verts: print('v',*v)
for f in faces: print('f',*f)
