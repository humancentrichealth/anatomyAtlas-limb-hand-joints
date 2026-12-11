# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Freeze the bilateral wrist and hand producer handoff after native verification."""
import json
from math import dist
import os
from pathlib import Path
from struct import unpack_from

import complete as p

m=p.m
A=p.A
C=p.C
g=p.g


def read(path):
    return json.loads(path.read_bytes())


def pin(path):
    row=A.pin(path)
    if os.name=="nt" and len(row["path"])>=248 and not row["path"].startswith("\\\\?\\"):
        row["path"]="\\\\?\\"+os.path.normpath(row["path"])
    return row


def term_hash(iri):
    value=0xcbf29ce484222325
    for byte in iri.encode("utf-8"):
        value=((value^byte)*0x100000001b3)&0xffffffffffffffff
    return value&0x0fffffffffffffff


def member(scope):
    return "outputs/sections/"+scope+".json"


def assess(side,kind):
    is_occupied=kind=="carpal"
    index=0 if is_occupied else 1 if kind=="radiocarpal" else 2
    scope=f"{side}-{kind}"+("-interface" if is_occupied else "")
    measured=g.measure(side,kind,p.LEAF)
    assert measured["genuine"]>=350 and measured["wallTriangles"]>=200,measured
    assert measured["offTargetComponents"]==0
    assert measured["primaryLoopCentreDifferenceMm"]<.10 and measured["primaryLoopAreaRelativeDifference"]<.015,measured
    native=g.native_section(scope)
    assert native["lumen_triangles"]==measured["rawRendererTriangles"]
    target=[leg for leg in native["pick_groups"] if leg["surface_region"]==2]
    assert len(target)==1 and target[0]["iri"]==m.CAVITIES[index]
    receipt=C/"review"/(scope+"-physical-qualified.json")
    measurement={"target":m.CAVITIES[index],"side":side,"articulation":kind,**measured}
    paths=list(g.source(scope))
    evidence={"side":side,"articulation":kind,"member":member(scope),"sourceSha256":measured["source"]["sha256"],
        "genuineLumenTriangles":measured["genuine"],"offTargetComponents":0,
        "excludedBoundaryTriangles":native["lumen_triangles"]-measured["genuine"],"mode":"occupied-interface" if is_occupied else "enclosed"}
    if is_occupied:
        assert measured["intactContentsContours"]==10 and measured["allContentsInsidePhysicalTunnel"],measured
        assert measured["tissueTriangles"]>=200 and measured["openCropPositivePath"],measured
        assert measured["intactContourRegistrationMaximumCentreMm"]<.07 and measured["intactContourRegistrationMaxRelativeDifference"]<.04,measured
        population=measured["populatedSignedField"]
        assert all(p["signedMetres"]<0 for p in population["preservedTendonAndMedianSamples"]),population
        assert population["positiveClearanceNodesWithinNativeContours"]>0
        contents=f"{side}-carpal-contents"
        paths.extend((*g.source(contents),*g.source(f"{side}-carpal-populated")))
        evidence.update({"intactPrimarySha256":measured["intactPrimary"]["sha256"],"intactTissueSection":member(contents),
           "intactTissueIri":m.CONTENTS,"intactTissueSourceSha256":measured["preservedTissueSource"]["sha256"],
           "qualifiedIntactTissueTriangles":measured["tissueTriangles"],"radialDepth":measured["radialDepth"],
           "sameCoordinateInterfaceProof":"Qualified descriptor centroids are inside both the native roofed canal and the matching intact tendon or median-nerve contour. Registered populated field retains bursal walls, tendon and nerve samples. The positive route exits through an authored longitudinal specimen crop.",
           "excludedResidualClearanceTriangles":measured["excludedUnoccupiedClearanceTriangles"],
           "excludedRawRasterOverreachTriangles":measured["excludedBoundaryTriangles"]})
    else:
        route=measured["sourceSdfRoute"]["anchors"]["selected_region"]
        assert route["signedDistance"]>0 and route["positiveGraphNodes"]>0 and not route["exterior"],route
    A.write_json(receipt,measurement)
    evidence["boundaryComparison"]=pin(receipt)
    evidence["artifacts"]=[pin(path) for path in (*paths,receipt)]
    if is_occupied:
        evidence["cutawayReceipt"]=pin(receipt)
        evidence["intactRegistrationEvidence"]=pin(receipt)
    return evidence


def geometry():
    v,_,_,digest=g.audit.geometry(p.LEAF)
    proof=m.RUN/"whole-geometric-screen.json"
    topology=read(proof) if proof.exists() else {}
    if topology.get("meshSHA256")!=digest:
        topology=g.audit.screen(p.LEAF)
    assert topology["triangles"]>=6000 and topology["properCrossings"]==topology["unbalancedEdges"]==0
    assert set(map(int,topology["edgeMultiplicity"]))=={2}
    rig=A.section_bytes(p.LEAF,16)
    lex=A.section_bytes(p.LEAF,8)
    specs,anchors=m.primary_rig()
    joints,closures=unpack_from("<HH",rig,8)
    assert rig[:4]==b"SKL2" and joints==len(specs) and closures==len(anchors)
    for i,(name,parent,_) in enumerate(specs):
        iri=name if name.startswith("urn:") else m.ASSET+"#"+name
        hid,p_index=unpack_from("<QH",rig,32+64*i)
        assert hid==term_hash(iri) and p_index==(65535 if parent is None else parent) and iri.encode() in lex
    physical_anchors=[]
    for i,(name,joint,point) in enumerate(anchors):
        at=32+64*(joints+i)
        iri=m.ASSET+"#"+name
        hid,ja,jb=unpack_from("<QHH",rig,at)
        first,second=unpack_from("<3f",rig,at+16),unpack_from("<3f",rig,at+28)
        nearest=min(dist(x,first) for x in v)
        assert hid==term_hash(iri) and ja==0 and jb==joint and first==second and dist(first,point)<2.0e-8 and nearest<.0001
        physical_anchors.append({"iri":iri,"nativeCoordinateM":first,"joint":joint,"nearestPhysicalVertexM":nearest})
    pose=[]
    for side,angle in (("right",26.),("left",23.)):
        frames=[]
        for name,value in (("rest",0.),("flexion",angle)):
            leaf=p.X/"motion"/f"{side}-index-pip-{name}.10d"
            profile=m.osteology.index_pose(side,value)["digit-2-distal-phalanx"][-1]
            expected=profile[0]
            vertices,_,_,_=g.audit.geometry(leaf)
            point=min(vertices,key=lambda z:dist(z,expected))
            assert dist(point,expected)<.0001
            frames.append({"source":pin(leaf),"angleDeg":value,"distalBoneVertexM":point})
        assert dist(frames[0]["distalBoneVertexM"],frames[1]["distalBoneVertexM"])>.005
        pose.append({"side":side,"nativePoseFrames":frames})
    path=C/"geometry-qualification.json"
    A.write_json(path,{**A.RIGHTS_JSON,"source":pin(p.LEAF),"topology":topology,"nativeSkl2JointCount":joints,
        "nativeSkl2Anchors":physical_anchors,"passivePipMotion":pose,"physicalRegistration":g.articular_registration(p.LEAF)})
    return topology,path


def freeze():
    topology,geometric=geometry()
    assert A.sha(p.PRIMARY)==A.sha(p.STRICT)
    model=read(C/"model-validation.json")["response"]["result"]
    model=model.get("structuredContent") or json.loads(model["content"][0]["text"])
    assert model["status"]=="pass" and read(C/"verify-native.json")["overall_technical_status"]=="pass"
    classes=(("carpal",),("radiocarpal",),("midcarpal","thumb-cmc"))
    targets={}
    for iri,kinds in zip(m.CAVITIES,classes):
        entries=[assess(side,kind) for kind in kinds for side in m.SIDES]
        targets[iri]={**entries[0],"counterparts":entries[1:]}
    reasons=("Coronal view of the exact bilateral wrist, midcarpal and MCP chart. Multiple anatomical regions use the neutral pick.",
             "Exact bilateral axial roofed tunnel section in the verified osteological chart at Y73 mm. Registered ipsilateral Y79 mm occupied sections carry the target picks.",
             "Sagittal section at the right capitate to third-ray chart. Exact comparisons preserve the multipartment morphology.")
    controls={name:{"member":member(name),"reason":reason} for (name,_),reason in zip(m.PLANES,reasons)}
    sections={}
    for path in (p.X/"sections").glob("*.json"):
        key=path.stem
        leaf=p.LEAF if key in controls else p.X/(m.stem(key)+".10d")
        row=read(path)
        assert row["source_sha256"]==A.sha(leaf)
        if key in controls:
            assert row["cut_wall_triangles"]>=200,(key,row)
        sections[key]={"member":member(key),"sourceMember":"outputs/"+leaf.name,"sourceSha256":A.sha(leaf),
                       "plane":row["plane_abcd"],"wallTriangles":row["cut_wall_triangles"],"lumenTriangles":row["lumen_triangles"],
                       "pickGroups":row["pick_groups"]}
    report=C/"target-and-plane-qualification.json"
    A.write_json(report,{**A.RIGHTS_JSON,"targetReviews":targets,"planeReviews":controls,"nativeSections":sections})
    files={"leaf":pin(p.LEAF),"field":pin(p.FIELD),"bundle":pin(p.PRIMARY),"structureVault":pin(C/(m.SLUG+".q42")),"elementVault":pin(C/"element.q42")}
    views={key:pin(p.PREVIEW/(base+"-view-assumed.png")) for key,base in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    receipts=[pin(path) for path in (geometric,report,C/"model-validation.json",C/"parameter-ledger.json",C/"semantic-parity.json",
        C/"source-register.json",C/"hmc-member-evidence.json",C/"verify-native.json",p.PREVIEW/"review-receipt.json",*sorted((C/"review").glob("*.json")))]
    row={"job":m.JOB,"assetId":m.ASSET,"producer":m.PRODUCER,"scope":p.s.SCOPE,"openScope":p.s.OPEN,
         "mode":"repaired","packageRoot":str(m.HERE),"files":files,"strictHmc":pin(p.STRICT),"threeViews":views,"reviewEvidence":receipts}
    selection=m.HERE/"selection.json"
    A.write_json(selection,{**A.RIGHTS_JSON,"schema":"qualia.anatomy.wave79.selection/v1","rows":[row]})
    refs={record["path"]:record for record in (pin(selection),row["strictHmc"],*files.values(),*views.values(),*receipts)}
    for observation in targets.values():
        for variant in [observation,*observation["counterparts"]]:
            for item in variant["artifacts"]:
                refs[item["path"]]=item
    for path in [Path(__file__),C/"source.vibe",C/"repack.vibe",m.RUN/"geometry/export/whole.10d",m.RUN/"whole-geometric-screen.json",
                 *p.X.rglob("*"),*(C/"supplementary").rglob("*")]:
        if path.is_file():
            item=pin(path)
            refs[item["path"]]=item
    result={**A.RIGHTS_JSON,"schema":"qualia.anatomy.producer-handoff/v1","job":m.JOB,"assetId":m.ASSET,"producer":m.PRODUCER,
         "candidateRun":"canonical","geometryAttempt":m.RUN.name,"hmc":str(p.PRIMARY),"candidateMember":"outputs/"+p.LEAF.name,
         "fieldMember":"outputs/"+p.FIELD.name,"meshTriangleCount":topology["triangles"],"reopenMatch":True,"scope":p.s.SCOPE,"openScope":p.s.OPEN,
         "targetReviews":targets,"planeReviews":controls,"sections":sections,"artifacts":list(refs.values())}
    print(A.write_json(m.HERE/"producer-handoff.json",result),flush=True)


if __name__=="__main__":
    freeze()
