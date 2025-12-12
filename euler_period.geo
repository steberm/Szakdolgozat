SetFactory("OpenCASCADE");
Include "model_params.pro";



//////////////////////////////////////////////////////////////////////

// ---- Torus generator ----
For i In {0 : angular_resolution}
    theta = i * 2*Pi/no_periods/angular_resolution;
    Circle(circle_offset+i) = {torus_radius,0,0, torus_r0+mod_depth*torus_r0*Cos[no_periods*theta]};
    Rotate { { 0,1,0 }, { 0,0,0 }, theta} { Curve{circle_offset+i}; } 
    Curve Loop(circle_offset+i) = circle_offset+i;
EndFor

// ---- Lofting the torus "skin" ----
ThruSections(torus_id) = {circle_offset:circle_offset+angular_resolution};


// ---- Cylinders: comp region shell + filament torus shell ----
Cylinder(10) = {0,-cyl_height/2,0, 0,cyl_height,0, outer_cyl_radius}; //cylinder of the outer boundary
Cylinder(11) = {0,-cyl_height/2*1.1,0, 0,cyl_height*1.1,0, inner_cyl_radius}; //cylinder of the inner boundary
Cylinder(12) = {0,-cyl_height/2,0, 0,cyl_height,0, (torus_radius+torus_r0+mod_depth*torus_r0)*outer_cyl_radius_ratio, 2*Pi/no_periods}; //1 period
Rotate { { 0,1,0 }, { 0,0,0 }, Pi/2 } { Volume{12}; } 

Cylinder(20) = {0,-filament_torus_sides/2,0, 0,filament_torus_sides,0, (torus_radius+filament_torus_sides/2)}; //outer cylinder of the filament torus
Cylinder(21) = {0,-filament_torus_sides/2,0, 0,filament_torus_sides,0, (torus_radius-filament_torus_sides/2)}; //inner cylinder of the filament torus


comp_reg = BooleanDifference{ Volume{10}; Delete; }{ Volume{11}; Delete; };

//support_reg = Duplicata{ Volume{comp_reg}; };

filament_torus = BooleanDifference{ Volume{20}; Delete; }{ Volume{21}; Delete; };

// ---- Computing the intersection of the 1 period wide cylinder and the other elements ----
comp_reg = BooleanIntersection{ Volume{comp_reg}; Delete; }{ Volume{12}; };
filament_torus = BooleanIntersection{ Volume{filament_torus}; Delete; }{ Volume{12}; };
torus_id = BooleanIntersection{ Volume{torus_id}; Delete; }{ Volume{12}; Delete; };


// ---- Getting each fragment of the geometry: Air, conductor-filament, filament ----


fragments[] = BooleanFragments{Volume{comp_reg};  Delete; } {Volume{filament_torus}; Volume{torus_id}; Delete;};

// ---- Defining the periodic surfaces as periodic for the Link constraint to work ----
Periodic Surface {35,41,46} = {37,43,47} Rotate { { 0,1,0 }, { 0,0,0 }, alpha};

// ---- Mesh sizing ----

// We can activate the calculation of mesh element sizes based on curvature
// (here with a target of 20 elements per 2*Pi radians):
Mesh.MeshSizeFromCurvature = 20;

// We can constraint the min and max element sizes to stay within reasonnable
// values (see `t10.geo' for more details):
Mesh.MeshSizeMin = 0.01*meshScale;
Mesh.MeshSizeMax = 0.6*meshScale;
// MeshSize{ PointsOf{ Volume{:}; } } = 0.5*meshScale; //Default
// MeshSize{ PointsOf{ Volume{20}; } } = 0.3*meshScale; //Filament Region
// MeshSize{ PointsOf{ Surface{39,40,42}; } } = 1*meshScale; //Bndr_comp_outer

// 2D mesh
Mesh 2;


Physical Volume("Conductor_without_filament_domain", 301) = {22} ;
Physical Volume("Filament_domain", 302) = {20} ;
Physical Volume("Air_domain", 303) = {21} ;

Physical Surface("Bndr_comp_outer", 401) = {39,40,42} ; //Top bottom and outer
Physical Surface("Bndr_comp_top", 406) = {40} ; //Top
Physical Surface("Bndr_comp_inner", 402) = {44} ; //inner 
Physical Surface("Per_Bndr1", 403) = {37,43,47} ; //Phi=0 cross section
Physical Surface("Per_Bndr2", 405) = {35,41,46} ; //Phi=alpha cross section
Physical Surface("Bndr", 404) = {45} ; //Boundary of conductor 

// Diagnostics (shows how many volumes/surfaces you ended with)
// For i In {0 : #fragments[] - 1}
//     Printf("Volumes: %g", fragments(i));
// EndFor
// Printf("Comp_reg ID: %.0f", comp_reg);
// Printf("Filament Torus ID: %.0f", filament_torus);
// Printf("AirDomain ID: %.0f", air_domain);

Printf("inner_cyl_radius: %.2f", inner_cyl_radius);
Printf("outer_cyl_radius: %.2f", outer_cyl_radius);
Printf("cyl_height: %.2f", cyl_height);
Printf("torus_radius: %.2f", torus_radius);
Printf("torus_r0: %.2f", torus_r0);