n=50
verts=[]
for y in range(n+1):
  for x in range(n+1):
    verts.append((x/float(n), y/float(n), 0.0))
faces=[]
for y in range(n):
  for x in range(n):
    i=y*(n+1)+x
    # vertices (1-indexed): i+1=(x,y), i+2=(x+1,y), i+n+2=(x,y+1), i+n+3=(x+1,y+1)
    faces.append((i+1, i+2, i+n+3))
    faces.append((i+1, i+n+3, i+n+2))
print(len(verts), len(faces))
for v in verts: print('v', *v)
for f in faces: print('f', *f)
