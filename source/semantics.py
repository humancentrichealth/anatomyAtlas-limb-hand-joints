# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Verified partonomy and registered articular cavity semantics."""
import json
from pathlib import Path

import author as m

A=m.A
C=m.CANON
NS=A.NS
ANATOMY=Path("C:/github/anatomy")
FMA="http://purl.org/sig/ont/fma/fma42352"
UBO="http://purl.obolibrary.org/obo/UBERON_0035038"
TERMS=((FMA,"carpal tunnel","C:/github/ontology/biomedical/FMA/fma.q42"),
       (UBO,"carpal tunnel","C:/github/ontology/biomedical/uberon/uberon.q42"))
LITERATURE=(("https://pubmed.ncbi.nlm.nih.gov/26156666/","Three-dimensional dissection measurements of transverse carpal ligament insertions"),
            ("https://pubmed.ncbi.nlm.nih.gov/23537443/","Quantitative cadaveric mapping of the four carpal insertions"),
            ("https://pubmed.ncbi.nlm.nih.gov/23607081/","MRI comparison of the osseous and soft-tissue carpal canal"),
            ("https://pubmed.ncbi.nlm.nih.gov/27405537/","Measurements of opposed thumb saddle curvature"))
SCOPE="Bilateral adult reference osseous wrists and hands with radiocarpal and midcarpal capsules, separately registered thumb saddle cavities, common CMC, MCP and digital interphalangeal capsules. A transverse retinacular roof and osseous-fit volar lining surround retained tendon and median nerve tissues with distinct radial and ulnar synovial bursal boundaries."
OPEN="Synthetic reference joint clearance and capsule thickness. The W77 tendon and nerve profiles retain their order and identity with a measured dorsopalmar section fit in the osteological chart. Native retinacular insertion bundles approach the roof and four osseous pillars within 0.1 mm, with finite separation retained between the tissue and bone geometry. Model anchors and passive poses are teaching witnesses. The registered Y79 mm carpal dissection preserves its open longitudinal passage and accompanies the Y73 mm exact whole-model comparison. Fluid pressure, vascular perfusion, calibrated ligament strain, patient-specific fit, and qualified clinical acceptance remain open."
PREFIX=f"""@prefix a: <{NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
"""


def query(vault,text):
    return json.loads(m.W.native(C,["sparql","--vault",vault,"--query",text,"--format","json","--limit",1000]).stdout)["bindings"]


def historic_sources():
    rows=json.loads(m.HIST.read_bytes())["jobs"]
    return {r["job"]:r for r in rows if r["job"] in ("LIMB-HAND-BONES","MUSC-UPPER",m.JOB)}


def sources_and_links():
    base=historic_sources()
    bone=base["LIMB-HAND-BONES"]["assetId"]+"#bilateral-carpal-tunnel-osseous-concavity-lumen"
    tendon=base["MUSC-UPPER"]["assetId"]+"#carpal-tunnel-common-flexor-synovial-sheath-lumen"
    records=[]
    for job,tip in (("LIMB-HAND-BONES",bone),("MUSC-UPPER",tendon)):
        verified=[]
        for role in ("elementVault","structureVault"):
            reference=base[job]["files"][role]
            vault=m.native_path(ANATOMY/reference["path"])
            pin=A.pin(vault,reference["sha256"])
            rows=query(vault,f"SELECT ?p ?o WHERE {{ <{tip}> ?p ?o }}")
            assert rows,(job,role)
            verified.append({"role":role,"source":pin,"nativeStatements":rows})
        records.append({"job":job,"selectedAsset":base[job]["assetId"],"verifiedTarget":tip,"vaults":verified,
                        "geometry":A.pin(m.native_path(ANATOMY/base[job]["files"]["leaf"]["path"]),base[job]["files"]["leaf"]["sha256"])})
    return base[m.JOB]["assetId"],bone,tendon,records


def graph(prior,bone,tendon):
    root=m.ASSET
    rights=f'<{root}> dct:rights "{A.RIGHTS}" ; dct:license <{A.LICENSE_IRI}> .\n'
    facts=[f'<{root}> a a:HumanAnatomy ; rdfs:label "Bilateral wrist and digital articulations" ; dct:isVersionOf <{prior}> .',
           f'<{m.WALL}> a a:ArticularAndRetinacularWall ; a:partOf <{root}> .',
           f'<{m.CONTENTS}> a a:RegisteredTendonAndNeuralTissue ; a:partOf <{root}> .',
           f'<{m.NEUTRAL}> a a:UnassignedMultipleCompartmentPick .',
           f'<{m.CAVITIES[0]}> a:compartmentOccupancy "tissue-occupied-dissection-interface" ; a:retainedTissue <{m.CONTENTS}> .',
           f'<{m.CAVITIES[0]}> a:hasOsseousConcavity <{bone}> ; a:containsRegisteredSheath <{tendon}> ; a:fmaReference <{FMA}> ; a:uberonReference <{UBO}> .']
    for x,label in zip(m.CAVITIES,("roofed carpal canals","radiocarpal synovial cavities","scoped midcarpal and anatomically separate thumb saddle cavities")):
        facts.append(f'<{x}> a a:NamedCavityReference ; a:partOf <{m.WALL}> ; rdfs:label "{label}" .')
    for side in m.SIDES:
        wrist=f"{root}#{side}-wrist"
        tissue=f"{root}#{side}-flexor-retinaculum"
        canal=f"{root}#{side}-roofed-carpal-canal"
        facts.extend((f'<{wrist}> a a:WristArticulation ; a:partOf <{root}> ; a:side "{side}" .',
           f'<{tissue}> a a:TransverseCarpalLigament ; a:partOf <{wrist}> .',
           f'<{canal}> a a:AnatomicalCanal ; a:partOf <{wrist}> ; a:roofedBy <{tissue}> ; a:partOf <{m.CAVITIES[0]}> .'))
        for label,_,_ in m.RETINACULAR_PILLARS:
            landmark=f"{root}#{side}-{label}"
            insertion=f"{landmark}-retinacular-insertion"
            facts.append(f'<{tissue}> a:attachmentLandmark <{landmark}> .')
            facts.append(f'<{insertion}> a a:ModeledRetinacularInsertion ; a:partOf <{tissue}> ; a:attachmentLandmark <{landmark}> .')
        for joint in m.articular_profiles():
            label=joint.replace("-"," ")
            native=f"{root}#{side}-{joint}"
            names={"thumb-cmc":"TrapeziometacarpalSaddle","radiocarpal":"RadiocarpalArticulation","midcarpal":"MidcarpalArticulation"}
            facts.append(f'<{native}> a a:{names.get(joint,"DigitalSynovialArticulation")} ; rdfs:label "{side} {label}" ; a:partOf <{wrist}> .')
            if joint in names:
                facts.append(f'<{m.CAVITIES[1 if joint=="radiocarpal" else 2]}> a:indexesSeparateSynovialRecess <{native}> .')
        for key,name,label in (("common-bursa","Eight FDP and FDS tendons","UlnarFlexorBursa"),("radial-bursa","Flexor pollicis longus tendon","RadialFlexorBursa"),("median-nerve","Median nerve","Nerve")):
            facts.append(f'<{root}#{side}-{key}> a a:{label} ; a:partOf <{canal}> ; rdfs:label "{name}" .')
        for kind in m.KINDS:
            member=f"{side}-{kind}"+("-interface" if kind=="carpal" else "")
            region=m.CAVITIES[0 if kind=="carpal" else 1 if kind=="radiocarpal" else 2]
            plane=",".join(A.fmt(v) for v in m.plane(kind))
            facts.append(f'<{root}#section-{member}> a a:NamedJointSection ; a:sectionLumen <{region}> ; a:plane "{plane}" .')
        facts.append(f'<{root}#section-{side}-carpal-contents> a a:IntactTissueSection ; a:sectionTissue <{m.CONTENTS}> ; a:sameCoordinateSection <{root}#section-{side}-carpal-interface> .')
    for name,plane in m.PLANES:
        vector=",".join(A.fmt(v) for v in plane)
        facts.append(f'<{root}#section-{name}> a a:MorphologySection ; a:plane "{vector}" .')
    _,anchors=m.primary_rig()
    for name,joint,p in anchors:
        point=",".join(A.fmt(v) for v in p)
        facts.append(f'<{root}#{name}> a a:NativeArticularAnchor ; a:meshCoordinateMetres "{point}" .')
    facts.extend(f'<{root}> dct:references <{url}> .' for url,_ in LITERATURE)
    return rights,"\n".join(facts)+"\n"


def compile():
    C.mkdir(parents=True,exist_ok=True)
    earlier,bone,tendon,linked=sources_and_links()
    rights,facts=graph(earlier,bone,tendon)
    shape=PREFIX+"""a:CavityClass a sh:NodeShape ; sh:targetClass a:NamedCavityReference ; sh:property a:OwnWall .
a:OwnWall sh:path a:partOf ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:NamedCut a sh:NodeShape ; sh:targetClass a:NamedJointSection ; sh:property a:Target .
a:Target sh:path a:sectionLumen ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
"""
    manifest=f'''schema: yaml-ld-q42/v2
id: "{m.ASSET}"
copyright: "{A.RIGHTS}"
license: "{A.LICENSE}"
license_iri: "{A.LICENSE_IRI}"
units: metre
geometry:
  leaf: export/{m.SLUG}.10d
  field: export/{m.SLUG}.sdfb
  spatial_resolutions: [56,48]
multiscale_strata_l0_l6:
  L0: Physical capsule surfaces and signed local section geometry
  L1: Native SKL2 articulated joint axes and registrations
  L2: Retinacular confinement and synovial clearance chart
  L3: Outside teaching scope
  L4: Gross tendon fascia nerve and cartilage relationships
  L5: Outside teaching scope
  L6QuantumPhysics: Outside teaching scope
'''
    documents={"element.n3":PREFIX+rights+facts,"element.shacl.ttl":shape,"manifest.q42.yaml":manifest,
               "element.shex":f"PREFIX a: <{NS}>\n<NamedCavityReference> {{ a:partOf IRI }}\n<NamedJointSection> {{ a:sectionLumen IRI }}\n",
               "partonomy-rules.n3":PREFIX+"{ ?a a:partOf ?b . ?b a:partOf ?c . } => { ?a a:regionalPartOf ?c . } .\n",
               "rights/authorship.n3":PREFIX+rights,"species.md":f"# Bilateral wrist and digit articulations\n\n{SCOPE}\n\n{OPEN}\n\n"+
               "\n".join(f"- [{label}]({url})" for url,label in LITERATURE)+"\n"}
    for name,body in documents.items():
        A.write_text(C/name,A.HEADER+body)
    terminology=[]
    for term,label,vault in TERMS:
        rows=query(Path(vault),f"SELECT ?label WHERE {{ <{term}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}")
        assert any(r["?label"].removesuffix("@en").strip('"').lower()==label for r in rows)
        terminology.append({"iri":term,"label":label,"source":A.pin(vault),"readback":rows})
    A.write_json(C/"source-register.json",{**A.RIGHTS_JSON,"references":linked,"goldenWrist":A.pin(m.W59),
        "osteologyNativeProfileSource":A.pin(m.BONE_PATH),"musculotendonNativeProfileSource":A.pin(m.MUSC_PATH),
        "musculotendonChartMap":{"units":"mm","X":"negative radial coordinate in the local osseous chart",
            "YStationOffset":m.SOFT_ROOT_Y,"ZDepthOffset":m.SOFT_ROOT_Z,"DorsopalmarDepthFit":m.SOFT_DEPTH_SCALE,
            "UlnarTopographyShear":m.ULNAR_TUNNEL_SHEAR,"normalAxisDirection":"hand distal Y and dorsal Z"},
        "verifiedActiveInput":A.pin(m.HIST),"ontology":terminology,"literature":[{"url":u,"label":v} for u,v in LITERATURE]})
    reports=[]
    for stem in ("element",m.SLUG):
        vault=C/(stem+".q42")
        if not vault.exists():
            m.W.native(C,["compile","--source",C/"element.n3","--out",vault,"--format","n3"],C/(stem+"-compile.log"))
        roots=query(vault,f"SELECT ?s WHERE {{ ?s a <{NS}NamedCavityReference> }}")
        occ=query(vault,f"SELECT ?s ?o WHERE {{ ?s <{NS}compartmentOccupancy> ?o }}")
        coupled=query(vault,f"SELECT ?bone ?tendon WHERE {{ <{m.CAVITIES[0]}> <{NS}hasOsseousConcavity> ?bone . <{m.CAVITIES[0]}> <{NS}containsRegisteredSheath> ?tendon }}")
        assert {r["?s"].strip("<>") for r in roots}==set(m.CAVITIES)
        assert len(occ)==1 and "tissue-occupied-dissection-interface" in occ[0]["?o"]
        assert [(r["?bone"].strip("<>"),r["?tendon"].strip("<>")) for r in coupled]==[(bone,tendon)]
        reports.append({"vault":A.pin(vault),"cavities":roots,"occupancy":occ,"verifiedCrossPackageRelations":coupled})
    assert {k:v for k,v in reports[0].items() if k!="vault"}=={k:v for k,v in reports[1].items() if k!="vault"}
    A.write_json(C/"semantic-parity.json",{**A.RIGHTS_JSON,"parity":True,"vaults":reports})


if __name__=="__main__":
    compile()
