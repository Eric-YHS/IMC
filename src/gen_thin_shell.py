# generate a thin-shell box [-1,1] x [-1,1] x [-0.05,0.05] with shared vertices
import sys
sys.path.insert(0,'.')
from gen_cube import cuboid

n=10
verts=[]
vmap={}
faces=[]
cuboid(verts, vmap, faces, 0,0,0, 2,2,0.1, n)
print(len(verts), len(faces))
for v in verts: print('v', *v)
for f in faces: print('f', *f)
