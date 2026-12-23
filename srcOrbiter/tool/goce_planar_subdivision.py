#!/usr/bin/env python3
"""Create a coplanar four-child NASTRAN tessellation of the GOCE BDF."""

from collections import Counter, defaultdict
from decimal import Decimal
import math

import numpy as np


def parse(path):
    lines = path.read_text().splitlines()
    vertices, facets = {}, {}
    index = 0
    ended = False
    while index < len(lines):
        line=lines[index]
        index+=1
        if line.startswith("$"):
            continue
        fields=line.split()
        if ended:
            raise ValueError("Records after ENDDATA")
        if fields[0]=="GRID*" and len(fields)==5 and fields[2]=="0":
            other=lines[index].split()
            index+=1
            if len(other)!=2 or other[0]!="*" or int(fields[1]) in vertices:
                raise ValueError("Invalid or duplicate GRID* record")
            vertices[int(fields[1])]=tuple(Decimal(s) for s in (*fields[3:],other[1]))
        elif fields[0]=="CTRIA3" and len(fields)==6 and int(fields[1]) not in facets:
            eid,pid,*nodes=map(int,fields[1:])
            facets[eid]=(pid,tuple(nodes))
        elif fields==["ENDDATA"]:
            ended=True
        else:
            raise ValueError(f"Unsupported BDF syntax at {path}:{index}")
    if not ended or not facets:
        raise ValueError("Incomplete GOCE BDF")
    return vertices,facets


def decimal_field(value):
    """Keep the most precise supported 16-column decimal representation."""
    for digits in range(28,1,-1):
        rounded=value.quantize(Decimal(1).scaleb(value.adjusted()-digits+1)).normalize()
        for item in sorted((format(rounded,"f"),format(rounded,"E")),key=len):
            if len(item)<=16:
                return f"{item:<16}"
    raise ValueError(f"Midpoint cannot be represented as a BDF coordinate: {value}")


def integrity(vertices,facets):
    edges=defaultdict(list)
    volume=[]
    areas=[]
    coords=np.array([[vertices[n] for n in ids] for _,ids in facets.values()],dtype=float)
    for (_,ids),(a,b,c) in zip(facets.values(),coords):
        for u,v in zip(ids,(*ids[1:],ids[0])):
            edges[tuple(sorted((u,v)))].append(1 if u<v else -1)
        areas.append(float(np.linalg.norm(np.cross(b-a,c-a))) / 2)
        volume.append(float(np.dot(a,np.cross(b,c))) / 6)
    if any(len(directions)!=2 or sum(directions)!=0 for directions in edges.values()) or min(areas)<=0:
        raise ValueError("Non-manifold edges, inconsistent winding or zero area")
    return dict(vertices=len(vertices),facets=len(facets),edges=len(edges),area_m2=math.fsum(areas),
                signed_volume_m3=math.fsum(volume),pid_counts=dict(Counter(pid for pid,_ in facets.values())))


def subdivide(original,output):
    vertices,facets=parse(original)
    before=integrity(vertices,facets)
    previous=set(vertices)
    midpoint_ids={}
    split={}
    children={}

    def midpoint(a,b):
        edge=tuple(sorted((a,b)))
        if edge not in midpoint_ids:
            index=max(previous)+len(midpoint_ids)+1
            midpoint_ids[edge]=index
            vertices[index]=tuple((u+v)/2 for u,v in zip(vertices[a],vertices[b]))
        return midpoint_ids[edge]

    for eid,(pid,(a,b,c)) in facets.items():
        ab,bc,ca=midpoint(a,b),midpoint(b,c),midpoint(c,a)
        face_ids=list(range(len(split)+1,len(split)+5))
        children[eid]=face_ids
        split.update({i:(pid,nodes) for i,nodes in zip(face_ids,((a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)))})
    text=["$ Coplanar midpoint subdivision. Original nodes retain their BDF text."]
    old_lines=original.read_text().splitlines()
    text.extend(line for line in old_lines if line.startswith(("GRID*","*")))
    for index in sorted(set(vertices)-previous):
        x,y,z=map(decimal_field,vertices[index])
        text.extend((f"{'GRID*':<8}{index:<16}{0:<16}{x}{y}",f"{'*':<8}{z}"))
    for eid,(pid,ids) in split.items():
        text.append(f"{'CTRIA3':<8}{eid:<8}{pid:<8}"+"".join(f"{i:<8}" for i in ids))
    text.append("ENDDATA")
    with output.open("x") as stream:
        stream.write("\n".join(text)+"\n")
    actual_vertices,actual_facets=parse(output)
    error=max(abs(x-y) for key,point in vertices.items() for x,y in zip(point,actual_vertices[key]))
    if any(actual_vertices[i]!=vertices[i] for i in previous) or error>Decimal("5e-14") or actual_facets!=split:
        raise ValueError("Serialized mesh exceeds the midpoint or connectivity tolerance")
    after=integrity(actual_vertices,actual_facets)
    for field in ("area_m2","signed_volume_m3"):
        if not math.isclose(before[field],after[field],rel_tol=2e-14):
            raise ValueError(f"Subdivision did not preserve {field}")
    return dict(original=before,subdivision=after,children_by_original_eid=children,
                max_coordinate_rounding_m=float(error))
