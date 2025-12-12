// 1. Compute T_bound. curlT_bound=j_const=I/CrossSection*e_phi in FilamentDomain, zero outside FilamentDomaiun. Solve (curlN_i,curlT_bound)=(curlN_i,j_const) in Region_Comp
// 2. Compute T for static current field in Region_Comp, T=T_bound outside CurrentDomain, hence also on Bndr. Solve  (curlN_i,curlT)=0 in Region_Comp
// 3. Compute A for static magnetic field from T in Region_Comp, boundary condition Bn=0 or Hxn=0. Solve (curlN_i,nu*curlA)=(N_i,curlT)
Include "model_params.pro";

Group{
    // The physical tags in the argumnent of Region[], must be specified in the *.geo File, they can have any values but must be unique. 
   // domains: 0<Phi<Alpha (Alpha=360°: closed conductor, no periodic boundary;  Alpha=360°/n: periodic at Phi=0 and Phi=Alpha)
    Region_Comp = Region[{301,302,303}]; // full computational domain: either a cylinder (CompDomain1), or a toroid of rectangular cross section (CompDomain2) enclosing  the conductor
    CurrentDomain = Region[{301,302}]; // Conductor, i.e. domain with current density: deformed toroid
    FilamentDomain = Region[302]; // Domain within CurrentDomain with constant current density: toroid with constant cross section
    AirDomain = Region[303]; // Subdomain of Region_Comp outside CurrentDomain
 
    //boundaries
    Bndr_Comp = Region[{401, 402}];  // Boundary of Region_Comp
    Bndr_Top = Region[{406}];  // Top boundary of Region_Comp
    Bndr_Comp2 = Region[402]; // Part of boundary of Region_Comp=CompDomain2 at r=r_min of rectangular toroid
    PerBndr1 = Region[403]; // Cross section Phi=0
    PerBndr2 = Region[405]; // Cross section Phi=alpha
    Bndr = Region[404];  // Boundary of conductor 
}



Function {
    DefineConstant[
        CrossSection=filament_torus_sides^2 // Cross section of FiamentDomain
        Khi_ampl = 1 //Amplitude of khi initial guess
        Alpha=alpha

        

        Dir = "res_euler/"        
    ];
    DefineFunction[
       j_const, nu
    ] ;

    nu[ Region_Comp ]  = 1. / (4.0e-7*Pi);
    j_const[FilamentDomain] =Current/CrossSection*Vector[-Sin[Atan2[Z[], X[]]#1], 0, Cos[#1] ]; 
    khi_initial[Region_Comp] =Khi_ampl*Atan2[Z[], X[]];
}
    
Jacobian {
    { Name Vol ;
        Case { 
            { Region All ; Jacobian Vol ; }
        }
    }
    { Name Sur ;
        Case { 
            { Region All ; Jacobian Sur ; }
        }
    }
}
Integration {
    { Name GaussInt ;
        Case {{
            Type Gauss ;
            Case {
                { GeoElement Line        ; NumberOfPoints  4 ; }
                { GeoElement Triangle    ; NumberOfPoints  4 ; }
                { GeoElement Quadrangle  ; NumberOfPoints  4 ; }
                { GeoElement Tetrahedron ; NumberOfPoints  4 ; }
                { GeoElement Hexahedron  ; NumberOfPoints  34 ; }
                { GeoElement Pyramid     ; NumberOfPoints  8 ; }
                { GeoElement Prism       ; NumberOfPoints  21 ; }
            }
        }}
    }
}

Constraint {
    { Name DirVec_3D ;
        Case {
          { Region AirDomain ; Type AssignFromResolution ; NameOfResolution  T_bound_System ; }  //using this as constraint for T, sets T=T_bound in AirDomain (and hence on Bndr as boundary condition)
        }
    }
    { Name DirHom ;
        Case {
          { Region Bndr_Comp ; Type Assign  ; Value 0. ; } // Axn=0 on the entire boundary of Region_Comp. This sets Bn=0 everywhere on Bndr_Comp
          
        }
    }
    { Name DirHom2 ;
        Case {
          { Region Bndr_Comp2 ; Type Assign  ; Value 0. ; }  // Axn=0 on Bndr_Comp2 (r=r_min). This is used as a constaint for A if Region_Comp=CompDomain2 and Hxn=0 on the parts of Bndr_Comp outside Bndr_Comp2
          
        }
    }
    { Name Khi_init ;
        Case {
          { Region Region_Comp ; Type Init  ; Value khi_initial[] ; }  // 
          
        }
    }
    { Name Per ;
        Case {
          { Region PerBndr1; Type Link; RegionRef PerBndr2;
            Coefficient 1; Function Vector[$X*Cos[Alpha]+$Z*Sin[Alpha],$Y,-1 * $X*Sin[Alpha]+$Z*Cos[Alpha]]; }  // to be used only if n>1, i.e. Alpha<360°
        }
    }
}
FunctionSpace {
    { Name Hcurl_t_3D ; Type Form1 ;
        BasisFunction {
        { Name se ; NameOfCoef te ; Function BF_Edge ;
            Support Region[{Region_Comp,CurrentDomain, AirDomain}] ; Entity EdgesOf[ All ] ; }  // CurrentDomain is specified to enable postprocessing on these entities
        }
        Constraint {
            { NameOfCoef te  ; EntityType EdgesOf ; NameOfConstraint DirVec_3D ; }
            { NameOfCoef te  ; EntityType EdgesOf ; NameOfConstraint Per ; }
}

    }
    { Name Hcurl_a_3D ; Type Form1 ;
        BasisFunction {
        { Name se ; NameOfCoef ae ; Function BF_Edge ;
            Support Region[Region_Comp] ; Entity EdgesOf[ All ] ; }
        }
        Constraint {
            { NameOfCoef ae  ; EntityType EdgesOf ; NameOfConstraint DirHom; }
            { NameOfCoef ae  ; EntityType EdgesOf ; NameOfConstraint Per ; }
        }
    }

    { Name Hregion_khi_3D ; Type Form0 ;
        BasisFunction {
        { Name se ; NameOfCoef khie ; Function BF_Node ;
            Support Region[Region_Comp] ; Entity NodesOf[ All ] ; }
        }
        Constraint {
            { NameOfCoef khie  ; EntityType NodesOf ; NameOfConstraint Khi_init ; }
        }
    }

    { Name Hregion_psi_3D ; Type Form0 ;
        BasisFunction {
        { Name se ; NameOfCoef psie ; Function BF_Node ;
            Support Region[Region_Comp] ; Entity NodesOf[ All ] ; }
        }
    }

}
    Formulation {
        { Name T_projection ; Type FemEquation ;
            Quantity {
                { Name T_bound  ; Type Local ; NameOfSpace Hcurl_t_3D ; }
            }
        
            Equation {
                Galerkin { [ Dof{d T_bound} , {d T_bound} ] ;
                    In Region_Comp ; Jacobian Vol ; Integration GaussInt ; }
                Galerkin { [ - j_const[] , {d T_bound} ] ;
                    In FilamentDomain ; Jacobian Vol ; Integration GaussInt ; }  // computes T_bound in Region_Comp to serve as constraint for T outside CurrentDomain (in AirDomain)
            }
        }

        { Name T_formalism ; Type FemEquation ;
            Quantity {
                { Name T  ; Type Local ; NameOfSpace Hcurl_t_3D ; }
            }
        
            Equation {
                Galerkin { [ Dof{d T} , {d T} ] ;
                    In Region_Comp ; Jacobian Vol ; Integration GaussInt ; }  // computes T in Region_Comp, static current field
            }
        }
        { Name A_formalism ; Type FemEquation ;
            Quantity {
                { Name A  ; Type Local ; NameOfSpace Hcurl_a_3D ; }
                { Name T  ; Type Local ; NameOfSpace Hcurl_t_3D ; }
            }
        
            Equation {
                Galerkin { [ nu[] * Dof{d A} , {d A} ] ;
                    In Region_Comp ; Jacobian Vol ; Integration GaussInt ; }
                Galerkin { [ - {T} , {d A} ] ;
                    In Region_Comp ; Jacobian Vol ; Integration GaussInt ; }  // computes A in region_Comp, magnetostatic field excited by static current field in conductor
            }
        }

        { Name Psi_formalism ; Type FemEquation ;
            Quantity {
                { Name A  ; Type Local ; NameOfSpace Hcurl_a_3D ; }
                { Name Khi  ; Type Local ; NameOfSpace Hregion_khi_3D ; }
                { Name Psi  ; Type Local ; NameOfSpace Hregion_psi_3D ; }
            }
            Equation {
                Galerkin { [ ({d Khi} /\ (Dof{d Psi} /\ {d Khi})) , {d Psi} ]  ;
                In Region_Comp ; Jacobian Vol ; Integration GaussInt ; }
                Galerkin { [  -({d Khi} /\ {d A}), {d Psi} ] ;
                In Region_Comp ; Jacobian Vol ; Integration GaussInt ; }  // computes Psi(n+1) from  from Khi(n) and A
            }
        }
        
        { Name Khi_formalism ; Type FemEquation ;
            Quantity {
                { Name A  ; Type Local ; NameOfSpace Hcurl_a_3D ; }
                { Name Khi  ; Type Local ; NameOfSpace Hregion_khi_3D ; }
                { Name Psi  ; Type Local ; NameOfSpace Hregion_psi_3D ; }
            }
        
            Equation {
                Galerkin { [ ({d Psi} /\ ({d Psi} /\ Dof{d Khi})) , {d Khi}] ;
                    In Region_Comp ; Jacobian Vol ; Integration GaussInt ; }
                Galerkin { [  -({d A} /\ {d Psi}), {d Khi}] ;
                    In Region_Comp ; Jacobian Vol ; Integration GaussInt ; }  // computes Khi(n+1) from  from Psi(n+1) and A
            }
        }
}

Resolution {
    { Name Main_System ;
        System {
            { Name SysT; NameOfFormulation T_formalism; }
            { Name SysA; NameOfFormulation A_formalism;}
            { Name SysPsi; NameOfFormulation Psi_formalism; }
            { Name SysKhi; NameOfFormulation Khi_formalism; }
        }
        Operation {          
            //SysT + Auxiliary Resolution (T_bound_System)

            InitSolution[SysT] ;
            InitSolution[SysA] ;

            Generate[SysT] ; 
            Solve[SysT] ;
            SaveSolution[SysT] ;
            PostOperation[Gmsh_T] ;


            Generate[SysA] ; 
            Solve[SysA] ;
            SaveSolution[SysA] ;
            PostOperation[Gmsh_A] ;

            //SetGlobalSolverOptions[" -ksp_type preonly -pc_type lu -pc_factor_mat_solver_type mumps"];
            InitSolution[SysKhi];

            SaveSolution[SysKhi] ;
            //PostOperation[Gmsh_Khi_init] ;

            If(flag_iter_loop==1)
                IterativeLoop[max_iter, eps_diff, relax_factor] {
                GenerateJac[SysPsi]; SolveJac[SysPsi];
                Generate[SysKhi]; Solve[SysKhi];
                }
                SaveSolution[SysPsi]; 
                SaveSolution[SysKhi];
            EndIf

            If(flag_iter_loop==0)
                For i In {1:max_iter}
                Generate[SysPsi]; Solve[SysPsi]; SaveSolution[SysPsi]; 
                Generate[SysKhi]; Solve[SysKhi]; SaveSolution[SysKhi];
                PostOperation[Gmsh_Error] ;
                EndFor
                
            EndIf
            

            
            
            PostOperation[Gmsh_Psi];
            PostOperation[Gmsh_Khi];

            }
    }
    { Name T_bound_System ;
        System {
            { Name SysT_bound; NameOfFormulation T_projection; DestinationSystem SysT ;}
            { Name SysT; NameOfFormulation T_formalism; }}
        Operation {
            CreateDir[Dir] ;  
            DeleteFile[StrCat[Dir,"b_error_int.txt"]];
            Generate[SysT_bound] ; 
            Solve[SysT_bound] ;
            SaveSolution[SysT_bound] ;
            PostOperation[Gmsh_T_bound] ;
            TransferSolution[SysT_bound] ;
            }
    }
    
}
  
PostProcessing {
    { Name T_bound_Post ; NameOfFormulation T_projection;
        PostQuantity {
            { Name j_bound; Value { Term { [ {d T_bound}] ; In CurrentDomain; Jacobian Vol; } } }
            { Name TotalCurrent; Value {
                    Integral { [CompY[ {d T_bound} ]]; In PerBndr1; Jacobian Sur; Integration GaussInt; }
                }
            }
        }
    }
    { Name T_Post ; NameOfFormulation T_formalism;
        PostQuantity {
            { Name j; Value { Term { [ {d T}] ; In CurrentDomain; Jacobian Vol; } } }
            { Name norm_j; Value { Term { [ Norm[{d T} ]]; In CurrentDomain; Jacobian Vol; } } }
            { Name TotalCurrent; Value {
                    Integral { [CompZ[ {d T} ]]; In PerBndr1; Jacobian Sur; Integration GaussInt; }
                }
            }
        }
    }
    { Name A_Post ; NameOfFormulation A_formalism; 
        PostQuantity {
            { Name b; Value { Term { [ {d A}] ; In Region_Comp; Jacobian Vol; } } }
            { Name h_t; Value { Term { [ Norm[nu[]*Vector[0, 1, 0] /\ {d A}]] ; In Region_Comp; Jacobian Vol; } } }
            { Name b_int; Value {
                Integral {Type Global; [ Norm[{d A}]]; In Region_Comp; Jacobian Vol; Integration GaussInt; }}
            }
        }
    }
    { Name Psi_Post ; NameOfFormulation Psi_formalism;
        PostQuantity {
            { Name psi; Value { Term { [ {Psi}] ; In Region_Comp; Jacobian Vol; } } }
        }
    }
    { Name Khi_Post ; NameOfFormulation Khi_formalism;
        PostQuantity {
            { Name khi; Value { Term { [ {Khi}] ; In Region_Comp; Jacobian Vol; } } }
            { Name b_approx; Value { Term { [ {d Khi} /\ {d Psi}] ; In Region_Comp; Jacobian Vol; } } }
            { Name b_error; Value { Term { [ ({d Khi} /\ {d Psi}-{d A})] ; In Region_Comp; Jacobian Vol; } } }
            { Name b_error_int; Value {
                Integral {Type Global; [ Norm[ {d Khi} /\ {d Psi}-{d A} ]]; In Region_Comp; Jacobian Vol; Integration GaussInt; }}
            }
        }
    }
    { Name Khi_init_Post ; NameOfFormulation Khi_formalism;
        PostQuantity {
            { Name khi_func; Value { Term { [ khi_initial[] ]; In Region_Comp ; Jacobian Vol; } } }
            { Name khi_init; Value { Term { [ {Khi}] ; In Region_Comp; Jacobian Vol; } } }
        }
    }
}

// *Customize output on Gmsh interface*
PostOperation Gmsh_T_bound UsingPost T_bound_Post {
    ExtGmsh     = ".pos";
    Print[ j_bound, OnElementsOf CurrentDomain, File StrCat[Dir,"J_bound",ExtGmsh], LastTimeStepOnly ] ;
}

PostOperation Gmsh_T UsingPost T_Post {
    ExtGmsh     = ".pos";
    Print[ j, OnElementsOf CurrentDomain, File StrCat[Dir,"J",ExtGmsh], LastTimeStepOnly ] ;
}

    PostOperation Gmsh_A UsingPost A_Post {
    ExtGmsh     = ".pos";
    Print[ b, OnElementsOf Region_Comp, File StrCat[Dir,"B",ExtGmsh], LastTimeStepOnly ] ;
    Print[ h_t, OnElementsOf Region_Comp, File StrCat[Dir,"H_t",ExtGmsh], LastTimeStepOnly ] ;
    Print[ b_int, OnRegion Region_Comp, File StrCat[Dir,"b_int.txt"], Format TimeTable, SendToServer "Output/B Integral"];
    Print[ b, OnPlane  { {l_x,l_y,l_z} {r_x,r_y,r_z} {u_x,u_y,u_z} } {no_grid_hor-1,no_grid_ver-1} , Format Table, File StrCat[Dir, "B_grid", Sprintf["%.0f",no_grid_hor], "x", Sprintf["%.0f",no_grid_ver], ".txt"] ] ;
}

PostOperation Gmsh_Psi UsingPost Psi_Post {
    ExtGmsh     = ".pos";
    Print[ psi, OnElementsOf Region_Comp, File StrCat[Dir,"Psi",ExtGmsh], LastTimeStepOnly ] ;
} 

PostOperation Gmsh_Khi UsingPost Khi_Post {
    ExtGmsh     = ".pos";
    Print[ khi, OnElementsOf Region_Comp, File StrCat[Dir,"Khi",ExtGmsh], LastTimeStepOnly ] ;
    Print[ b_approx, OnElementsOf Region_Comp, File StrCat[Dir,"B_approx",ExtGmsh], LastTimeStepOnly ] ;
    Print[ b_error, OnElementsOf Region_Comp, File StrCat[Dir,"b_error",ExtGmsh], LastTimeStepOnly ] ;
    //Print[ b_error_int, OnRegion Region_Comp, File StrCat[Dir,"b_error_int.txt"], Format TimeTable, SendToServer "Output/B Error Integral"];
} 
PostOperation Gmsh_Error UsingPost Khi_Post {
    ExtGmsh     = ".pos";
    Print[ b_error_int, OnRegion Region_Comp, File >> StrCat[Dir,"b_error_int.txt"], Format TimeTable, SendToServer "Output/B Error Integral"];
} 
PostOperation Gmsh_Khi_init UsingPost Khi_init_Post {
    ExtGmsh     = ".pos";
    Print[ khi_init, OnElementsOf Region_Comp, File StrCat[Dir,"khi_init",ExtGmsh], LastTimeStepOnly ] ;
    Print[ khi_func, OnElementsOf Region_Comp, File StrCat[Dir,"khi_func",ExtGmsh], LastTimeStepOnly ] ;
}


    
    
    DefineConstant[
        R_ = {"Main_System", Name "GetDP/1ResolutionChoices", Visible 0},
        C_ = {"-solve -v2", Name "GetDP/9ComputeCommand", Visible 0}
        P_ = {"", Name "GetDP/2PostOperationChoices", Visible 0}
    ];