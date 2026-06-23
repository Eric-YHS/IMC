# generate a cube [-1,1]^3 with each face subdivided n x n, sharing vertices along edges
import math

def rounded(v, digits=12):
    return tuple(round(float(x), digits) for x in v)

def cuboid(verts, vmap, faces, cx, cy, cz, sx, sy, sz, n):
    # face params: (origin offset axis u axis v) in local face coordinates
    # Each face is centered at cx +/- sx/2 etc, with local axes along two dimensions.
    params = [
        ((1,0,0),(0,1,0),(0,0,1)),   # +X : u x v = +X
        ((-1,0,0),(0,0,1),(0,1,0)),  # -X : u x v = -X
        ((0,1,0),(-1,0,0),(0,0,1)),  # +Y : u x v = +Y
        ((0,-1,0),(1,0,0),(0,0,1)),  # -Y : u x v = -Y
        ((0,0,1),(1,0,0),(0,1,0)),   # +Z : u x v = +Z
        ((0,0,-1),(0,1,0),(1,0,0)),  # -Z : u x v = -Z
    ]
    scale = (sx, sy, sz)
    for (ox,oy,oz),(ux,uy,uz),(vx,vy,vz) in params:
        origin = (cx + 0.5*sx*ox, cy + 0.5*sy*oy, cz + 0.5*sz*oz)
        base = len(verts)
        grid = []
        for y in range(n+1):
            row = []
            for x in range(n+1):
                u = (x/float(n) - 0.5) * 2.0
                vv = (y/float(n) - 0.5) * 2.0
                coord = (
                    origin[0] + 0.5*sx*ux*u + 0.5*sx*vx*vv,
                    origin[1] + 0.5*sy*uy*u + 0.5*sy*vy*vv,
                    origin[2] + 0.5*sz*uz*u + 0.5*sz*vz*vv,
                )
                key = rounded(coord)
                if key not in vmap:
                    vmap[key] = len(verts)
                    verts.append(coord)
                row.append(vmap[key])
            grid.append(row)
        for y in range(n):
            for x in range(n):
                i00 = grid[y][x]
                i10 = grid[y][x+1]
                i01 = grid[y+1][x]
                i11 = grid[y+1][x+1]
                faces.append((i00+1, i10+1, i11+1))
                faces.append((i00+1, i11+1, i01+1))

if __name__ == '__main__':
    n=10
    verts=[]
    vmap={}
    faces=[]
    cuboid(verts, vmap, faces, 0,0,0, 2,2,2, n)
    print(len(verts), len(faces))
    for v in verts: print('v', *v)
    for f in faces: print('f', *f)
