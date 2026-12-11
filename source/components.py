# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Match proper native intersection witnesses to their authored part profiles."""
from collections import defaultdict
from pathlib import Path
import sys

import author as m
from native_cap_audit import geometry,screen


def name_components(leaf,side):
    points,faces,_,_=geometry(leaf)
    parent=list(range(len(points)))

    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i

    seen={}
    for i,point in enumerate(points):
        if point in seen:
            parent[i]=seen[point]
        else:
            seen[point]=i
    for a,b,c in faces:
        ra=root(a)
        parent[root(b)]=ra
        parent[root(c)]=ra
    groups=defaultdict(list)
    for i,(a,_,_) in enumerate(faces):
        groups[root(a)].append(i)

    def bounds(v):
        return tuple(fn(p[i] for p in v) for fn in (min,max) for i in range(3))

    authored={}
    before=m.loft
    old_merge=m.merge

    def remember(rows,key,rings,caps=True):
        authored[key]=bounds([p for ring in rings for p in ring])
        return key

    try:
        m.loft=remember
        m.merge=lambda rows,key,parts:key
        m.gross([],(side,))
    finally:
        m.loft=before
        m.merge=old_merge
    spans={}
    for ids in groups.values():
        box=bounds([points[i] for ix in ids for i in faces[ix]])
        name=min(authored,key=lambda k:sum(abs(u-v) for u,v in zip(box,authored[k])))
        for ix in ids:
            spans[ix]=(name,ids[0],len(ids))
    return spans,points,faces


if __name__=="__main__":
    leaf=Path(sys.argv[1])
    spans,points,faces=name_components(leaf,sys.argv[2])
    if len(sys.argv)>3:
        for face_id in map(int,sys.argv[3:]):
            print(face_id,spans[face_id],[tuple(round(1000*x,5) for x in points[j]) for j in faces[face_id]])
    else:
        data=screen(leaf,True)
        groups=defaultdict(list)
        for a,b in data["firstPairs"]:
            groups[tuple(sorted((spans[a],spans[b])))].append((a,b))
        data["firstPairs"]=data["firstPairs"][:8]
        print(data,flush=True)
        for (a,b),ids in sorted(groups.items(),key=lambda row:-len(row[1])):
            pair=ids[0]
            point=[points[j] for i in pair for j in faces[i]]
            mean=tuple(round(1000*sum(p[k] for p in point)/len(point),4) for k in range(3))
            print(len(ids),a,b,pair,mean,flush=True)
