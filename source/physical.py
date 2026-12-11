# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native cut, containment and same-coordinate articular metrology."""
import json
from math import dist
import os
from pathlib import Path
import sys

import author as m
import native_cap_audit as audit

LOCAL=m.HERE/os.environ.get("W79_P3_REGIONAL_NATIVE",m.RUN.name)
FLUID=m.HERE/os.environ.get("W79_P3_FLUID_NATIVE",LOCAL.name)
INTERFACE=m.HERE/os.environ.get("W79_P3_INTERFACE_NATIVE",LOCAL.name)


def source_run(scope):
    if scope=="whole":
        return m.RUN
    if scope.endswith("-carpal-interface"):
        return INTERFACE
    return LOCAL if "carpal-" in scope else FLUID


def source(scope):
    run=source_run(scope)
    directory=run/("field-"+scope)/"export"
    leaf=directory/(m.stem(scope)+".10d")
    return leaf,leaf.with_suffix(".sdfb"),directory/"sections"/(scope+".json")


def area(poly):
    return abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(poly,poly[1:]+poly[:1])))*.5e-10


def inside(point,poly):
    x,y=point
    return bool(sum((a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]
                    for a,b in zip(poly,poly[1:]+poly[:1]))%2)


def centre(poly):
    return tuple(sum(point[k] for point in poly)/len(poly) for k in range(2))


def nearest_loop(mask,loops):
    x=centre(mask)
    a=area(mask)
    return min(loops,key=lambda p:abs(area(p)-a)+dist(x,centre(p))**2*1e-10)


def radial_bounds(loops,boundary):
    origin=centre(boundary)

    def depth(p):
        ray=(p[0]-origin[0],p[1]-origin[1])
        if ray==(0,0):
            return 0.
        intersects=[]
        for a,b in zip(boundary,boundary[1:]+boundary[:1]):
            ux,uz=a[0]-origin[0],a[1]-origin[1]
            ex,ez=b[0]-a[0],b[1]-a[1]
            den=ray[0]*ez-ray[1]*ex
            if not den:
                continue
            t=(ux*ez-uz*ex)/den
            s=(ux*ray[1]-uz*ray[0])/den
            if t>0 and 0<=s<=1:
                intersects.append(t)
        return 1/min(intersects)

    measured=[]
    for poly in loops:
        samples=[depth(((1-f)*a[0]+f*b[0],(1-f)*a[1]+f*b[1])) for a,b in zip(poly,poly[1:]+poly[:1]) for f in (0,.125,.25,.375,.50,.625,.75,.875)]
        measured.append((0 if inside(origin,poly) else min(samples),max(samples)))
    bounds=[min(v[0] for v in measured),max(v[1] for v in measured)]
    assert 0<=bounds[0]<bounds[1]<1,bounds
    return {"radialDepth":bounds,"perTendonAndNerveDepth":measured,"axisXZMetres":[k*1e-8 for k in origin],
            "radialConvention":"Measured native tunnel section axis at zero and first inner wall along an in-plane ray at one"}


def native_section(scope):
    leaf,field,receipt=source(scope)
    descriptor=json.loads(receipt.read_bytes())
    assert descriptor["source_sha256"]==m.A.sha(leaf)
    assert m.A.section_bytes(leaf,24)==field.read_bytes()
    return descriptor


def measure(side,kind,primary):
    occupied=kind=="carpal"
    scope=f"{side}-{kind}"+("-interface" if occupied else "")
    leaf,field,_=source(scope)
    descriptor=native_section(scope)
    plane=descriptor["plane_abcd"]
    inner=min(audit.mesh_planes(leaf,plane),key=area)
    entire=audit.mesh_planes(primary,plane)
    full_inner=nearest_loop(inner,entire)
    relative=abs(area(inner)-area(full_inner))/area(inner)
    distance=dist(centre(inner),centre(full_inner))*1e-5
    measured=audit.exact_centroid_filter(field,leaf,plane)
    x,z=centre(inner)
    seed=(x*1e-8,-plane[3],z*1e-8)
    corridor={"selected_region":lambda p:abs(p[0]-seed[0])<.00145 and abs(p[2]-seed[2])<.00145} if occupied else None
    route=audit.inspect_routes(field,{"selected_region":seed},corridor)
    count=descriptor["cut_wall_triangles"]
    result={**m.A.RIGHTS_JSON,**measured,"scope":scope,"planeAbcd":plane,"source":m.A.pin(leaf),
            "field":m.A.pin(field),"intactPrimary":m.A.pin(primary),"wallTriangles":count,"sourceSdfRoute":route,
            "primaryLoopAreaMm2":area(full_inner),"primaryLoopAreaRelativeDifference":relative,
            "primaryLoopCentreDifferenceMm":distance,"genuine":measured["centroidsInsideNativeContour"]}
    if not occupied:
        return result
    contents,content_field,_=source(f"{side}-carpal-contents")
    desc_tissue=native_section(f"{side}-carpal-contents")
    assert desc_tissue["plane_abcd"]==plane
    material=audit.mesh_planes(contents,plane)
    cortex=[p for p in material if all(inside(point,inner) for point in p)]
    result.update({"preservedTissueSource":m.A.pin(contents),"preservedTissueField":m.A.pin(content_field),
       "tissueTriangles":desc_tissue["cut_wall_triangles"],"intactContentsContours":len(material),"allContentsInsidePhysicalTunnel":len(cortex)==len(material)==10,
       "intactContourRegistrationMaxRelativeDifference":max(abs(area(a)-area(nearest_loop(a,entire)))/area(a) for a in material),
       "intactContourRegistrationMaximumCentreMm":max(dist(centre(a),centre(nearest_loop(a,entire)))*1e-5 for a in material),
       "physicalTendonAndMedianAxialAreaMm2":sum(map(area,material)),
       "openCropPositivePath":route["anchors"]["selected_region"].get("exteriorPathM",[]),
       "compartmentOccupancy":"tissue-occupied-dissection-interface"})
    if len(cortex)==10 and measured["sampledCapComponents"]==1:
        centroids,_=audit.section_caps(field,plane)
        occupied=sum(inside((q[0]*1e8,q[2]*1e8),inner) and any(inside((q[0]*1e8,q[2]*1e8),p) for p in material) for q in centroids)
        result.update({"genuine":occupied,"excludedUnoccupiedClearanceTriangles":measured["centroidsInsideNativeContour"]-occupied,
                      "physicalResidualAreaMm2":area(inner)-sum(map(area,material)),**radial_bounds(material,inner)})
    pop,pop_field,_=source(f"{side}-carpal-populated")
    if pop.exists() and len(cortex)==10:
        pop_details=native_section(f"{side}-carpal-populated")
        grid,sgn,nearest,world,_,_=audit.renderer_field(pop_field)
        centres=[centre(q) for q in material]
        cores=[nearest((u*1e-8,seed[1],v*1e-8)) for u,v in centres]
        selected,_=audit.section_caps(pop_field,plane)
        remainder=sum(inside((q[0]*1e8,q[2]*1e8),inner) and not any(inside((q[0]*1e8,q[2]*1e8),p) for p in material) for q in selected)
        yi=cores[0][1]
        residual_nodes=[]
        for i in range(grid["dim"][0]):
            for j in range(grid["dim"][2]):
                node=(i,yi,j)
                x,_,z=world(node)
                projected=(x*1e8,z*1e8)
                if inside(projected,inner) and not any(inside(projected,p) for p in material) and sgn(node)>0:
                    residual_nodes.append((sgn(node),world(node)))
        result["populatedSignedField"]={"leaf":m.A.pin(pop),"field":m.A.pin(pop_field),"rawPositiveTriangles":pop_details["lumen_triangles"],
           "signedClearanceTrianglesWithinPhysicalRoofAndOutsideNativeContents":remainder,
           "positiveClearanceNodesWithinNativeContours":len(residual_nodes),
           "strongestPositiveClearanceSamples":[{"coordinateM":p,"signedMetres":d} for d,p in sorted(residual_nodes,reverse=True)[:8]],
           "preservedTendonAndMedianSamples":[{"coordinateM":world(q),"signedMetres":sgn(q)} for q in cores]}
    return result


def articular_registration(primary):
    from semantics import ANATOMY,historic_sources
    prior=historic_sources()["LIMB-HAND-BONES"]["files"]["leaf"]
    reference=m.native_path(ANATOMY/prior["path"])
    assert m.A.sha(reference)==prior["sha256"]
    native,_,_,_=audit.geometry(primary)
    original,_,_,_=audit.geometry(reference)
    all_sides=[]
    for side in m.SIDES:
        authored=m.osteology.side_bones(side)
        registered={}
        for name,rings in authored.items():
            samples=[rings[i][j] for i in (0,len(rings)//2,len(rings)-1) for j in (0,8,16,24)]
            drift=[min(dist(point,p) for p in native) for point in samples]
            original_drift=[min(dist(point,p) for p in original) for point in samples]
            assert max(drift)<.0001 and max(original_drift)<.0001,(side,name,max(drift),max(original_drift))
            registered[name]={"sampleCount":len(samples),"maximumSurfaceVertexDriftM":max(drift),
                              "maximumVerifiedOsteologyVertexDriftM":max(original_drift)}
        supporting={}
        for key,bone,band,start,end,rings in m.insertion_patches():
            rp,bp=m.paired([[start,end]],side)[0]
            if side=="left":
                rp,bp=bp,rp
            true_rp=min(native,key=lambda point:dist(point,rp))
            true_bp=min(native,key=lambda point:dist(point,bp))
            assert dist(rp,true_rp)<.0001 and dist(bp,true_bp)<.0001
            sampled=m.paired([rings[0],rings[-1]],side)
            patch_tissue=min((min(native,key=lambda point:dist(point,expected)) for expected in sampled[0]),key=lambda point:dist(point,true_rp))
            patch_bone=min((min(native,key=lambda point:dist(point,expected)) for expected in sampled[1]),key=lambda point:dist(point,true_bp))
            assert 0<dist(patch_tissue,true_rp)<.0001 and 0<dist(patch_bone,true_bp)<.0001
            supporting[key]={"skeleton":bone,"roofBoundaryPointM":true_rp,"boneBoundaryPointM":true_bp,
                            "originalSpanMm":dist(true_rp,true_bp)*1000,"band":band,
                            "tissueInsertionPatchM":patch_tissue,"boneInsertionPatchM":patch_bone,
                            "tissueRegistrationGapMm":dist(patch_tissue,true_rp)*1000,
                            "osseousRegistrationGapMm":dist(patch_bone,true_bp)*1000}
        orient=1 if side=="right" else -1
        profile=m.articular_profiles()["thumb-cmc"]
        _,rim=m.joint_capsule(m.articular_profiles(),"thumb-cmc")
        bottom=m.paired(rim[0:1],side)[0]
        top=m.paired(rim[-1:],side)[0]
        q=len(bottom)//4
        saddle=[]
        for facet in (bottom,top):
            plane_pair=[min(native,key=lambda p:dist(p,r)) for r in (facet[0],facet[q],facet[q*2],facet[q*3])]
            along_1=(plane_pair[0][1]+plane_pair[2][1])*.5
            along_2=(plane_pair[1][1]+plane_pair[3][1])*.5
            saddle.append({"nativeSamplesM":plane_pair,"crossAxisElevationDifferenceMm":(along_1-along_2)*1000})
        all_sides.append({"side":side,"orientation":orient,"osteologyRegistrations":registered,"retinaculumAndCarpalReferences":supporting,
                          "nativeOpposedThumbSaddleFaces":saddle,"thumbSaddleNominalJointYmm":profile[0],
                          "nativeDigitalCapsuleCount":len(m.articular_profiles())-7})
    return {"verifiedOsteologicalReference":m.A.pin(reference),"sides":all_sides,
            "pairedBoneRegistrationUnits":"metres; physical close approach expressed in millimetres"}


if __name__=="__main__":
    primary=Path(sys.argv[1]) if len(sys.argv)>1 else m.RUN/"geometry/export/whole.10d"
    for side in m.SIDES:
        for kind in m.KINDS:
            try:
                result=measure(side,kind,primary)
                print(side,kind,{x:result.get(x) for x in ("genuine","wallTriangles","offTargetComponents","intactContentsContours",
                       "allContentsInsidePhysicalTunnel","primaryLoopCentreDifferenceMm","intactContourRegistrationMaximumCentreMm")},flush=True)
                m.A.write_json(m.RUN/"measurements"/f"{side}-{kind}.json",result)
            except (AssertionError,FileNotFoundError,ValueError) as error:
                print(side,kind,type(error).__name__,str(error),flush=True)
