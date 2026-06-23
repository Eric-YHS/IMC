# generate a UV sphere radius 1
import math
n=16  # stacks (number of latitude segments)
m=24  # slices
verts=[]
faces=[]
# north pole index 0, rings 1..n-1, south pole
verts.append((0.0,1.0,0.0))
for i in range(1,n):
    theta=math.pi*i/n
    sinth=math.sin(theta)
    costh=math.cos(theta)
    for j in range(m):
        phi=2*math.pi*j/m
        verts.append((sinth*math.cos(phi), costh, sinth*math.sin(phi)))
verts.append((0.0,-1.0,0.0))
# index helpers: top/bottom vertex for latitude i (0..n)
def idx(i,j):
    if i==0: return 0
    if i==n: return len(verts)-1
    return 1+(i-1)*m+j
for i in range(n):
    for j in range(m):
        j1=(j+1)%m
        if i==0:
            # north cap: pole, j+1, j
            faces.append((idx(0,0)+1, idx(1,j1)+1, idx(1,j)+1))
        elif i==n-1:
            # south cap: pole, j, j+1
            faces.append((idx(n,0)+1, idx(n-1,j)+1, idx(n-1,j1)+1))
        else:
            a=idx(i,j); b=idx(i,j1); c=idx(i+1,j1); d=idx(i+1,j)
            faces.append((a+1,b+1,d+1))
            faces.append((b+1,c+1,d+1))
print(len(verts),len(faces))
for v in verts: print('v',*v)
for f in faces: print('f',*f)
