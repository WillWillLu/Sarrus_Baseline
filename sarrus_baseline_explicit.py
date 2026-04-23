# -*- coding: utf-8 -*-
"""
Engineering-simplified Sarrus-inspired baseline for Abaqus/Explicit.

This script creates a single-leg impact model intended as a baseline for
comparison with the thesis shock absorber concept.

Important simplifications in this first version:
1. It is not a geometric reproduction of Zhang et al. (2019).
2. The baseline energy absorber is represented as three vertical thin-walled corrugated shell sectors.
3. Each sector spans one third of the circumference to approximate the paper's three shell mechanisms.
4. The model targets a severe single-leg landing case for an 18.5 kg UAV.

Typical usage:
    abaqus cae noGUI=Algorithms/sarrus_baseline_explicit.py
"""

import math
import os

from abaqus import *
from abaqusConstants import *
from caeModules import *
from driverUtils import executeOnCaeStartup
import regionToolset
import mesh

executeOnCaeStartup()


def set_design_parameters():
    """Return the parameter dictionary used by the whole script."""
    params = {}
    env_submit = os.environ.get('ABAQUS_SUBMIT_JOB', '').strip().lower()
    env_cpus = os.environ.get('ABAQUS_NUM_CPUS', '').strip()
    env_model_name = os.environ.get('ABAQUS_MODEL_NAME', '').strip()
    env_job_name = os.environ.get('ABAQUS_JOB_NAME', '').strip()

    def env_float(name, default):
        value = os.environ.get(name, '').strip()
        try:
            return float(value) if value else default
        except ValueError:
            return default

    def env_int(name, default):
        value = os.environ.get(name, '').strip()
        try:
            return int(value) if value else default
        except ValueError:
            return default

    # Model and job names
    params['model_name'] = env_model_name if env_model_name else 'SarrusBaseline'
    params['job_name'] = env_job_name if env_job_name else 'SarrusBaseline_Explicit'

    # Impact case
    params['uav_mass_total'] = 18.5          # kg
    params['impact_velocity'] = 5.0          # m/s

    # Geometry in mm
    params['leg_height'] = env_float('ABAQUS_LEG_HEIGHT', 150.0)
    params['top_plate_length'] = 120.0
    params['top_plate_width'] = 120.0
    params['top_plate_thickness'] = 8.0
    params['bottom_plate_length'] = 140.0
    params['bottom_plate_width'] = 140.0
    params['bottom_plate_thickness'] = 10.0
    params['member_cylinder_radius'] = env_float('ABAQUS_MEMBER_RADIUS', 48.0)
    params['member_wall_thickness'] = env_float('ABAQUS_MEMBER_THICKNESS', 4.0)
    params['member_height'] = params['leg_height']
    params['member_corrugation_count'] = env_int('ABAQUS_CORRUGATION_COUNT', 12)
    params['member_corrugation_amplitude'] = env_float('ABAQUS_CORRUGATION_AMPLITUDE', 3.0)
    params['member_mid_bulge'] = env_float('ABAQUS_MEMBER_MID_BULGE', 8.0)
    params['member_end_straight'] = 12.0
    params['member_end_band'] = 8.0
    params['member_sector_angle'] = env_float('ABAQUS_MEMBER_SECTOR_ANGLE', 90.0)
    params['ground_clearance'] = 0.0
    params['use_mandrel'] = False
    params['mandrel_radius'] = 18.0
    params['mandrel_clearance_top'] = 6.0
    params['mandrel_clearance_bottom'] = 6.0

    # Material properties in MPa, tonne/mm^3 for Abaqus-mm-tonne-second system
    # 1 kg = 0.001 tonne
    # density here is written in tonne/mm^3
    params['member_material_name'] = 'Material-TPU95AHF'
    params['member_density'] = 1.22e-9
    params['member_mu1'] = 0.03216
    params['member_alpha1'] = 5.771
    params['member_mu2'] = 11.444
    params['member_alpha2'] = -1.808
    params['member_D1'] = 0.0
    params['member_D2'] = 0.0

    params['plate_density'] = 7.80e-9
    params['plate_E'] = 210000.0
    params['plate_nu'] = 0.30

    # Analysis controls
    params['step_time'] = 0.035
    params['field_intervals'] = 120
    params['history_intervals'] = 400
    params['friction_coefficient'] = 0.20

    # Meshing
    params['member_seed'] = 8.0
    params['plate_seed'] = 10.0

    # Output / automation
    params['submit_job'] = env_submit in ('1', 'true', 'yes', 'on')
    params['num_cpus'] = int(env_cpus) if env_cpus.isdigit() else 4

    return params


def cleanup_existing_model(model_name):
    if model_name in mdb.models.keys():
        del mdb.models[model_name]


def create_materials_and_sections(model, params):
    """Define materials and sections."""
    model.Material(name=params['member_material_name'])
    model.materials[params['member_material_name']].Density(
        table=((params['member_density'],),)
    )
    model.materials[params['member_material_name']].Hyperelastic(
        materialType=ISOTROPIC,
        testData=OFF,
        type=OGDEN,
        moduliTimeScale=LONG_TERM,
        n=2,
        volumetricResponse=VOLUMETRIC_DATA,
        table=(
            (
                params['member_mu1'],
                params['member_alpha1'],
                params['member_mu2'],
                params['member_alpha2'],
                params['member_D1'],
                params['member_D2'],
            ),
        ),
    )

    model.Material(name='PlateMaterial')
    model.materials['PlateMaterial'].Density(table=((params['plate_density'],),))
    model.materials['PlateMaterial'].Elastic(
        table=((params['plate_E'], params['plate_nu']),)
    )

    model.HomogeneousShellSection(
        name='MemberSection',
        preIntegrate=OFF,
        material=params['member_material_name'],
        thicknessType=UNIFORM,
        thickness=params['member_wall_thickness'],
        thicknessField='',
        idealization=NO_IDEALIZATION,
        poissonDefinition=DEFAULT,
        thicknessModulus=None,
        temperature=GRADIENT,
        useDensity=OFF,
        integrationRule=SIMPSON,
        numIntPts=5,
    )

    model.HomogeneousSolidSection(
        name='PlateSection',
        material='PlateMaterial',
        thickness=None,
    )


def build_plate_part(model, name, length, width, thickness):
    """Create a solid rectangular plate."""
    sketch = model.ConstrainedSketch(name=name + '_sketch', sheetSize=400.0)
    sketch.rectangle(
        point1=(-0.5 * length, -0.5 * width),
        point2=(0.5 * length, 0.5 * width),
    )
    part = model.Part(name=name, dimensionality=THREE_D, type=DEFORMABLE_BODY)
    part.BaseSolidExtrude(sketch=sketch, depth=thickness)
    del model.sketches[name + '_sketch']
    return part


def build_member_part(model, params):
    """Create one vertical thin-walled corrugated cylindrical shell sector."""
    radius = params['member_cylinder_radius']
    height = params['member_height']
    count = int(params['member_corrugation_count'])
    amp = params['member_corrugation_amplitude']
    mid_bulge = params['member_mid_bulge']
    end_straight = params['member_end_straight']

    if count < 1:
        raise ValueError('member_corrugation_count must be at least 1')
    if radius - amp <= 0.0:
        raise ValueError('member_corrugation_amplitude is too large for member_cylinder_radius')
    if 2.0 * end_straight >= height:
        raise ValueError('member_end_straight is too large for member_height')

    pitch = (height - 2.0 * end_straight) / float(count)
    if pitch <= 0.0:
        raise ValueError('member_height is too short for the chosen corrugation count')

    profile = model.ConstrainedSketch(name='MemberProfile_sketch', sheetSize=400.0)
    profile.ConstructionLine(point1=(0.0, -50.0), point2=(0.0, height + 50.0))

    def bulge_offset(z_val):
        if z_val <= end_straight or z_val >= height - end_straight:
            return 0.0
        xi = (z_val - end_straight) / (height - 2.0 * end_straight)
        return mid_bulge * math.sin(math.pi * xi) ** 2

    pts = [(radius, 0.0), (radius, end_straight)]
    for i in range(count):
        z0 = end_straight + i * pitch
        z1 = z0 + 0.5 * pitch
        z2 = z0 + pitch
        pts.extend(
            [
                (radius + bulge_offset(z1) + amp, z1),
                (radius + bulge_offset(z2), z2),
            ]
        )
    pts.append((radius, height))

    profile.Spline(points=tuple(pts))

    part = model.Part(name='MemberStrip', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    part.BaseShellRevolve(
        sketch=profile,
        angle=params['member_sector_angle'],
        flipRevolveDirection=OFF,
    )
    del model.sketches['MemberProfile_sketch']
    return part


def assign_sections(model):
    """Assign sections to all parts."""
    member_part = model.parts['MemberStrip']
    region = regionToolset.Region(faces=member_part.faces[:])
    member_part.SectionAssignment(
        region=region,
        sectionName='MemberSection',
        offset=0.0,
        offsetType=MIDDLE_SURFACE,
        offsetField='',
        thicknessAssignment=FROM_SECTION,
    )

    for name in ('TopPlate', 'BottomPlate'):
        part = model.parts[name]
        region = regionToolset.Region(cells=part.cells[:])
        part.SectionAssignment(region=region, sectionName='PlateSection', offset=0.0)


def build_geometry(model, params):
    """Create all parts required by the baseline."""
    build_plate_part(
        model,
        'TopPlate',
        params['top_plate_length'],
        params['top_plate_width'],
        params['top_plate_thickness'],
    )
    build_plate_part(
        model,
        'BottomPlate',
        params['bottom_plate_length'],
        params['bottom_plate_width'],
        params['bottom_plate_thickness'],
    )
    build_member_part(model, params)
    if params['use_mandrel']:
        build_mandrel_part(model, params)
    assign_sections(model)


def build_mandrel_part(model, params):
    """Create a central rigid mandrel to discourage inward collapse."""
    radius = params['mandrel_radius']
    height = (
        params['member_height']
        - params['mandrel_clearance_top']
        - params['mandrel_clearance_bottom']
    )
    if height <= 0.0:
        raise ValueError('Mandrel height must be positive')

    sketch = model.ConstrainedSketch(name='Mandrel_sketch', sheetSize=400.0)
    sketch.CircleByCenterPerimeter(center=(0.0, 0.0), point1=(radius, 0.0))
    part = model.Part(name='Mandrel', dimensionality=THREE_D, type=DISCRETE_RIGID_SURFACE)
    part.BaseShellExtrude(sketch=sketch, depth=height)
    del model.sketches['Mandrel_sketch']


def create_reference_points(assembly, params):
    """Create reference points for top mass and bottom support."""
    top_z = params['bottom_plate_thickness'] + params['leg_height'] + params['top_plate_thickness']
    bottom_z = 0.5 * params['bottom_plate_thickness']

    top_rp = assembly.ReferencePoint(point=(0.0, 0.0, top_z + 30.0))
    bottom_rp = assembly.ReferencePoint(point=(0.0, 0.0, bottom_z))

    return (
        assembly.referencePoints[top_rp.id],
        assembly.referencePoints[bottom_rp.id],
    )


def assemble_model(model, params):
    """Create the assembly and place all instances."""
    assembly = model.rootAssembly
    assembly.DatumCsysByDefault(CARTESIAN)

    assembly.Instance(name='TopPlate-1', part=model.parts['TopPlate'], dependent=ON)
    assembly.Instance(name='BottomPlate-1', part=model.parts['BottomPlate'], dependent=ON)

    # Position top and bottom plates
    assembly.translate(
        instanceList=('BottomPlate-1',),
        vector=(0.0, 0.0, params['ground_clearance']),
    )
    assembly.translate(
        instanceList=('TopPlate-1',),
        vector=(0.0, 0.0, params['bottom_plate_thickness'] + params['leg_height']),
    )
    if params['use_mandrel']:
        assembly.Instance(name='Mandrel-1', part=model.parts['Mandrel'], dependent=ON)
        assembly.translate(
            instanceList=('Mandrel-1',),
            vector=(
                0.0,
                0.0,
                params['bottom_plate_thickness'] + params['mandrel_clearance_bottom'],
            ),
        )

    # Create the simplified vertical cylindrical baseline member.
    create_cylindrical_member_instance(model, assembly, params)

    top_rp, bottom_rp = create_reference_points(assembly, params)

    if params['use_mandrel']:
        mandrel_rp = assembly.ReferencePoint(
            point=(
                0.0,
                0.0,
                params['bottom_plate_thickness'] + 0.5 * params['member_height'],
            )
        )
        mandrel_ref = assembly.referencePoints[mandrel_rp.id]
        assembly.Set(name='RP_MANDREL', referencePoints=(mandrel_ref,))
        mandrel_faces = assembly.instances['Mandrel-1'].faces[:]
        model.RigidBody(
            name='MandrelRigidBody',
            refPointRegion=regionToolset.Region(referencePoints=(mandrel_ref,)),
            bodyRegion=regionToolset.Region(faces=mandrel_faces),
        )

    return top_rp, bottom_rp


def create_cylindrical_member_instance(model, assembly, params):
    """Place three corrugated cylindrical shell sectors between the two plates."""
    member_part = model.parts['MemberStrip']
    instance_names = ('Member-1', 'Member-2', 'Member-3')
    sector_angles = (0.0, 120.0, 240.0)

    for name, sector_angle in zip(instance_names, sector_angles):
        assembly.Instance(name=name, part=member_part, dependent=ON)
        assembly.rotate(
            instanceList=(name,),
            axisPoint=(0.0, 0.0, 0.0),
            axisDirection=(1.0, 0.0, 0.0),
            angle=90.0,
        )
        assembly.rotate(
            instanceList=(name,),
            axisPoint=(0.0, 0.0, 0.0),
            axisDirection=(0.0, 0.0, 1.0),
            angle=sector_angle,
        )
        assembly.translate(
            instanceList=(name,),
            vector=(0.0, 0.0, params['bottom_plate_thickness']),
        )


def create_sets_and_surfaces(model, params, top_rp, bottom_rp):
    """Create sets and surfaces used by BCs, couplings, ties, and outputs."""
    assembly = model.rootAssembly

    # Reference point sets
    assembly.Set(name='RP_TOP', referencePoints=(top_rp,))
    assembly.Set(name='RP_BOTTOM', referencePoints=(bottom_rp,))

    # Top and bottom plate surfaces for coupling
    top_faces = assembly.instances['TopPlate-1'].faces
    bottom_faces = assembly.instances['BottomPlate-1'].faces

    top_top_face = top_faces.getByBoundingBox(
        xMin=-1.0e6, yMin=-1.0e6, zMin=params['bottom_plate_thickness'] + params['leg_height'] + params['top_plate_thickness'] - 0.2,
        xMax=1.0e6, yMax=1.0e6, zMax=params['bottom_plate_thickness'] + params['leg_height'] + params['top_plate_thickness'] + 0.2
    )
    top_bottom_face = top_faces.getByBoundingBox(
        xMin=-1.0e6, yMin=-1.0e6, zMin=params['bottom_plate_thickness'] + params['leg_height'] - 0.2,
        xMax=1.0e6, yMax=1.0e6, zMax=params['bottom_plate_thickness'] + params['leg_height'] + 0.2
    )
    bottom_top_face = bottom_faces.getByBoundingBox(
        xMin=-1.0e6, yMin=-1.0e6, zMin=params['bottom_plate_thickness'] - 0.2,
        xMax=1.0e6, yMax=1.0e6, zMax=params['bottom_plate_thickness'] + 0.2
    )
    bottom_bottom_face = bottom_faces.getByBoundingBox(
        xMin=-1.0e6, yMin=-1.0e6, zMin=params['ground_clearance'] - 0.2,
        xMax=1.0e6, yMax=1.0e6, zMax=params['ground_clearance'] + 0.2
    )

    assembly.Surface(name='TOP_SURF', side1Faces=top_top_face)
    assembly.Surface(name='TOP_BOTTOM_SURF', side1Faces=top_bottom_face)
    assembly.Surface(name='BOTTOM_TOP_SURF', side1Faces=bottom_top_face)
    assembly.Surface(name='BOTTOM_BASE_SURF', side1Faces=bottom_bottom_face)
    if params['use_mandrel']:
        mandrel_faces = assembly.instances['Mandrel-1'].faces[:]
        assembly.Surface(name='MANDREL_SURF', side2Faces=mandrel_faces)

    # Member end edges and hinge reference points.
    # For each sector instance, collect the full top/bottom edge bands by a
    # local z-slab query. Selecting only the single closest edge leaves most
    # of the sector effectively unattached.
    z_bottom = params['bottom_plate_thickness']
    z_top = params['bottom_plate_thickness'] + params['leg_height']
    hinge_radius = params['member_cylinder_radius']
    sector_angles = (0.0, 120.0, 240.0)
    for inst_name, sector_angle_deg in zip(('Member-1', 'Member-2', 'Member-3'), sector_angles):
        inst = assembly.instances[inst_name]
        theta = math.radians(sector_angle_deg + 0.5 * params['member_sector_angle'])
        z_tol = max(1.0, 0.25 * params['member_end_straight'])
        bottom_edges = inst.edges.getByBoundingBox(
            xMin=-1.0e6,
            yMin=-1.0e6,
            zMin=z_bottom - z_tol,
            xMax=1.0e6,
            yMax=1.0e6,
            zMax=z_bottom + z_tol,
        )
        top_edges = inst.edges.getByBoundingBox(
            xMin=-1.0e6,
            yMin=-1.0e6,
            zMin=z_top - z_tol,
            xMax=1.0e6,
            yMax=1.0e6,
            zMax=z_top + z_tol,
        )

        if len(bottom_edges) == 0 or len(top_edges) == 0:
            raise ValueError(
                'Failed to collect full end edges for {0}. '
                'Try increasing member_end_straight or z tolerance.'.format(inst_name)
            )

        assembly.Set(name=inst_name + '_BOTTOM_EDGE', edges=bottom_edges)
        assembly.Set(name=inst_name + '_TOP_EDGE', edges=top_edges)
        x_pos = hinge_radius * math.cos(theta)
        y_pos = hinge_radius * math.sin(theta)
        bottom_hinge = assembly.ReferencePoint(point=(x_pos, y_pos, z_bottom))
        top_hinge = assembly.ReferencePoint(point=(x_pos, y_pos, z_top))
        assembly.Set(
            name=inst_name + '_BOTTOM_HINGE_RP',
            referencePoints=(assembly.referencePoints[bottom_hinge.id],),
        )
        assembly.Set(
            name=inst_name + '_TOP_HINGE_RP',
            referencePoints=(assembly.referencePoints[top_hinge.id],),
        )


def create_constraints_and_mass(model, params):
    """Create couplings, tie constraints, point mass, and support constraints."""
    assembly = model.rootAssembly

    # Coupling top and bottom plates to their reference points
    model.Coupling(
        name='TopPlateCoupling',
        controlPoint=assembly.sets['RP_TOP'],
        surface=assembly.surfaces['TOP_SURF'],
        influenceRadius=WHOLE_SURFACE,
        couplingType=KINEMATIC,
        localCsys=None,
        u1=ON, u2=ON, u3=ON, ur1=ON, ur2=ON, ur3=ON,
    )
    model.Coupling(
        name='BottomPlateCoupling',
        controlPoint=assembly.sets['RP_BOTTOM'],
        surface=assembly.surfaces['BOTTOM_TOP_SURF'],
        influenceRadius=WHOLE_SURFACE,
        couplingType=KINEMATIC,
        localCsys=None,
        u1=ON, u2=ON, u3=ON, ur1=ON, ur2=ON, ur3=ON,
    )

    # Robust attachment of shell sectors to the upper and lower plates.
    # The hinge-guided approximation proved too fragile during packaging
    # and did not keep the full bottom edge attached. For now, use the
    # full edge-to-plate ties so the baseline attachment is physically
    # well-defined.
    for inst_name in ('Member-1', 'Member-2', 'Member-3'):
        model.Tie(
            inst_name + '_BottomEdgeTie',
            assembly.surfaces['BOTTOM_TOP_SURF'],
            assembly.sets[inst_name + '_BOTTOM_EDGE'],
            positionToleranceMethod=COMPUTED,
            adjust=ON,
            tieRotations=ON,
            thickness=ON,
        )
        model.Tie(
            inst_name + '_TopEdgeTie',
            assembly.surfaces['TOP_BOTTOM_SURF'],
            assembly.sets[inst_name + '_TOP_EDGE'],
            positionToleranceMethod=COMPUTED,
            adjust=ON,
            tieRotations=ON,
            thickness=ON,
        )

    # Concentrated mass at the top reference point
    assembly.engineeringFeatures.PointMassInertia(
        name='TopImpactMass',
        region=assembly.sets['RP_TOP'],
        mass=params['uav_mass_total'] * 0.001,   # tonne
        i11=0.0, i22=0.0, i33=0.0,
        alpha=0.0, composite=0.0,
    )


def create_contact(model, params):
    """Define general contact, including self-contact and mandrel contact."""
    model.ContactProperty('GeneralContactProperty')
    model.interactionProperties['GeneralContactProperty'].TangentialBehavior(
        formulation=PENALTY,
        directionality=ISOTROPIC,
        slipRateDependency=OFF,
        pressureDependency=OFF,
        temperatureDependency=OFF,
        dependencies=0,
        table=((params['friction_coefficient'],),),
        shearStressLimit=None,
        maximumElasticSlip=FRACTION,
        fraction=0.005,
        elasticSlipStiffness=None,
    )
    model.interactionProperties['GeneralContactProperty'].NormalBehavior(
        pressureOverclosure=HARD,
        allowSeparation=ON,
        constraintEnforcementMethod=DEFAULT,
    )

    model.ContactExp(name='GeneralContact', createStepName='Initial')
    model.interactions['GeneralContact'].includedPairs.setValuesInStep(
        stepName='Step-Impact',
        useAllstar=ON,
    )
    model.interactions['GeneralContact'].contactPropertyAssignments.appendInStep(
        stepName='Step-Impact',
        assignments=((GLOBAL, SELF, 'GeneralContactProperty'),),
    )


def create_step_and_bcs(model, params):
    """Create explicit step, velocity, and boundary conditions."""
    assembly = model.rootAssembly

    model.ExplicitDynamicsStep(
        name='Step-Impact',
        previous='Initial',
        timePeriod=params['step_time'],
        improvedDtMethod=ON,
    )

    model.fieldOutputRequests['F-Output-1'].setValues(
        variables=('S', 'PEEQ', 'LE', 'U', 'V', 'A', 'RF', 'CF', 'STATUS'),
        numIntervals=params['field_intervals'],
    )

    model.HistoryOutputRequest(
        name='H-RP-Top',
        createStepName='Step-Impact',
        variables=('U3', 'V3', 'A3', 'RF3'),
        region=assembly.sets['RP_TOP'],
        numIntervals=params['history_intervals'],
    )
    model.HistoryOutputRequest(
        name='H-RP-Bottom',
        createStepName='Step-Impact',
        variables=('U3', 'RF3'),
        region=assembly.sets['RP_BOTTOM'],
        numIntervals=params['history_intervals'],
    )
    model.HistoryOutputRequest(
        name='H-Energies',
        createStepName='Step-Impact',
        variables=('ALLKE', 'ALLIE', 'ALLSE', 'ALLPD', 'ALLCD', 'ETOTAL'),
        region=MODEL,
        numIntervals=params['history_intervals'],
    )

    # Bottom support fixed
    model.DisplacementBC(
        name='BC-BottomFix',
        createStepName='Initial',
        region=assembly.sets['RP_BOTTOM'],
        u1=0.0, u2=0.0, u3=0.0,
        ur1=0.0, ur2=0.0, ur3=0.0,
        amplitude=UNSET,
        distributionType=UNIFORM,
        fieldName='',
        localCsys=None,
    )

    if params['use_mandrel']:
        model.DisplacementBC(
            name='BC-MandrelFix',
            createStepName='Initial',
            region=assembly.sets['RP_MANDREL'],
            u1=0.0, u2=0.0, u3=0.0,
            ur1=0.0, ur2=0.0, ur3=0.0,
            amplitude=UNSET,
            distributionType=UNIFORM,
            fieldName='',
            localCsys=None,
        )

    # Top guide: force the impact mass to move only vertically
    model.DisplacementBC(
        name='BC-TopGuide',
        createStepName='Initial',
        region=assembly.sets['RP_TOP'],
        u1=0.0, u2=0.0, u3=UNSET,
        ur1=0.0, ur2=0.0, ur3=0.0,
        amplitude=UNSET,
        distributionType=UNIFORM,
        fieldName='',
        localCsys=None,
    )

    # Initial impact velocity: downward in global Z
    model.Velocity(
        name='IC-ImpactVelocity',
        region=assembly.sets['RP_TOP'],
        distributionType=MAGNITUDE,
        velocity1=0.0,
        velocity2=0.0,
        velocity3=-params['impact_velocity'] * 1000.0,   # mm/s
        omega=0.0,
    )


def seed_and_mesh_part(part, element_type_name, seed_size):
    part.seedPart(size=seed_size, deviationFactor=0.1, minSizeFactor=0.1)

    if element_type_name == 'shell':
        elem_type = mesh.ElemType(elemCode=S4R, elemLibrary=EXPLICIT, secondOrderAccuracy=OFF)
        regions = (part.faces[:],)
        part.setElementType(regions=regions, elemTypes=(elem_type,))
    elif element_type_name == 'solid':
        elem_type_1 = mesh.ElemType(elemCode=C3D8R, elemLibrary=EXPLICIT, kinematicSplit=AVERAGE_STRAIN, hourglassControl=DEFAULT)
        elem_type_2 = mesh.ElemType(elemCode=C3D6, elemLibrary=EXPLICIT)
        elem_type_3 = mesh.ElemType(elemCode=C3D4, elemLibrary=EXPLICIT)
        regions = (part.cells[:],)
        part.setElementType(regions=regions, elemTypes=(elem_type_1, elem_type_2, elem_type_3))
    elif element_type_name == 'rigid':
        elem_type = mesh.ElemType(elemCode=R3D4, elemLibrary=EXPLICIT)
        regions = (part.faces[:],)
        part.setElementType(regions=regions, elemTypes=(elem_type,))
    part.generateMesh()


def mesh_model(model, params):
    """Mesh all deformable parts."""
    seed_and_mesh_part(model.parts['MemberStrip'], 'shell', params['member_seed'])
    seed_and_mesh_part(model.parts['TopPlate'], 'solid', params['plate_seed'])
    seed_and_mesh_part(model.parts['BottomPlate'], 'solid', params['plate_seed'])
    if params['use_mandrel']:
        seed_and_mesh_part(model.parts['Mandrel'], 'rigid', params['plate_seed'])


def create_job(model_name, job_name, num_cpus):
    """Create the Abaqus job."""
    if job_name in mdb.jobs.keys():
        del mdb.jobs[job_name]

    mdb.Job(
        name=job_name,
        model=model_name,
        description='Single-leg Sarrus-inspired explicit impact baseline',
        type=ANALYSIS,
        explicitPrecision=SINGLE,
        nodalOutputPrecision=SINGLE,
        echoPrint=OFF,
        modelPrint=OFF,
        contactPrint=OFF,
        historyPrint=OFF,
        multiprocessingMode=DEFAULT,
        numCpus=num_cpus,
        numDomains=num_cpus,
    )


def save_parameter_report(params):
    """Write a simple text report next to the script for traceability."""
    if '__file__' in globals():
        script_dir = os.path.dirname(os.path.abspath(__file__))
    else:
        script_dir = os.getcwd()
    report_path = os.path.join(script_dir, 'sarrus_baseline_explicit_report.txt')
    f = open(report_path, 'w')
    try:
        f.write('Sarrus-inspired baseline parameters\n')
        f.write('=================================\n')
        keys = sorted(params.keys())
        for key in keys:
            f.write('{0}: {1}\n'.format(key, params[key]))
    finally:
        f.close()


def build_model(params):
    """Main model build pipeline."""
    cleanup_existing_model(params['model_name'])
    model = mdb.Model(name=params['model_name'], modelType=STANDARD_EXPLICIT)

    create_materials_and_sections(model, params)
    build_geometry(model, params)
    mesh_model(model, params)
    top_rp, bottom_rp = assemble_model(model, params)
    create_sets_and_surfaces(model, params, top_rp, bottom_rp)
    create_constraints_and_mass(model, params)
    create_step_and_bcs(model, params)
    create_contact(model, params)
    create_job(params['model_name'], params['job_name'], params['num_cpus'])
    save_parameter_report(params)


def main():
    params = set_design_parameters()
    build_model(params)

    if params['submit_job']:
        mdb.jobs[params['job_name']].submit(consistencyChecking=OFF)
        mdb.jobs[params['job_name']].waitForCompletion()


if __name__ == '__main__':
    main()
