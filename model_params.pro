no_periods = 9; //Number of periods in the change in the small radius of the torus
alpha=2*Pi/no_periods;
mod_depth = 0.2; //Ratio of the change in the small radius of the torus to the small radius
angular_resolution=30; //Number of circles building up the torus
meshScale = 0.2;
Current = 1.5e7;  // value of the current in the cumcuctor

max_iter = 40;
eps_diff = 1e-4;
relax_factor = 1;
flag_iter_loop = 0;


//Geometry Parametres
torus_radius = 10; //Big radius of the torus
torus_r0 = 2; //Base small radius of the torus
cyl_height_ratio = 3; //Ratio of the height of the cylinder that is the outer boundary of the computational region and the maximal small radius
outer_cyl_radius_ratio = 1.4; //Ratio of the radius of the outer cylinder and the big+maximal small radius of the torus
inner_cyl_radius_ratio = 0.4; //Ratio of the radius of the inner cylinder and the big-maximal small radius of the torus
filament_torus_sides = 0.3*torus_r0; //Height and width of the filament torus (rectegular cross section)

circle_offset = 1000; //Arbitrary offset number of the curved loops building up the torus
cyl_height= 2*(torus_r0+mod_depth*torus_r0)*cyl_height_ratio;
torus_id = 1;

//PostOp Parametres
no_grid_ver = 120;
no_grid_hor = 136;


outer_cyl_radius = (torus_radius+torus_r0+mod_depth*torus_r0)*outer_cyl_radius_ratio;
inner_cyl_radius = (torus_radius-torus_r0-mod_depth*torus_r0)*inner_cyl_radius_ratio;

//Exporting sample points
//Vector[$X*Cos[Alpha]+$Z*Sin[Alpha],$Y,-1 * $X*Sin[Alpha]+$Z*Cos[Alpha]]
fi = alpha/2;
l_x = inner_cyl_radius*Cos[fi]*1.0001;
l_y = -cyl_height/2*0.99;
l_z = -inner_cyl_radius*Sin[fi]*1.0001;

r_x = outer_cyl_radius*Cos[fi]*0.999;
r_y = -cyl_height/2*0.99;
r_z = -outer_cyl_radius*Sin[fi]*0.999;

u_x = inner_cyl_radius*Cos[fi]*1.0001;
u_y = cyl_height/2*0.99;
u_z = -inner_cyl_radius*Sin[fi]*1.0001;