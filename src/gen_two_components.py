# generate two separate cubes as two connected components
import sys
sys.path.insert(0,'.')
from gen_cube import cuboid

n=8
verts=[]
vmap={}
faces=[]
cuboid(verts, vmap, faces, -1.2, 0, 0, 1.6, 1.6, 1.6, n)
cuboid(verts, vmap, faces,  1.2, 0, 0, 1.6, 1.6, 1.6, n)
print(len(verts), len(faces))
for v in verts: print('v', *v)
for f in faces: print('f', *f)
