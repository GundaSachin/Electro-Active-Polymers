C!======================================================================
      module global
      !  This module is used to transfer SDV's from the UEL to the 
      !  UVARM so that SDV's can be visualized on a dummy mesh
      !
      !  globalSdv(X,Y,Z)
      !   X - element pointer
      !   Y - integration point pointer
      !   Z - SDV pointer
      !
      !  numElem
      !   Total number of elements in the real mesh, the dummy
      !   mesh needs to have the same number of elements, and 
      !   the dummy mesh needs to have the same number of integ
      !   points. You must set that parameter value here.
      !
      !  ofset
      !   ofset in the real mesh numbers and the dummy mesh 
      !   numbers. You must set that parameter value here.
      !
      integer numelem, ofset,elCount,err
      real*8, allocatable :: globalSdv(:,:,:)
      end module global
C!======================================================================
      subroutine UVARM(uvar,direct,t,time,dtime,cmname,orname,
     1 nuvarm,noel,npt,layer,kspt,kstep,kinc,ndi,nshr,coord,
     2 jmac,jmatyp,matlayo,laccfla)
      ! This subroutine is used to transfer SDV's from the UEL
      ! onto the dummy mesh for viewing.
      use global
      include 'ABA_PARAM.INC'
      character*80 cmname,orname
      character*3 flgray(15)
      dimension uvar(nuvarm),direct(3,3),t(3,3),time(2)
      dimension array(15),jarray(15),jmac(*),jmatyp(*),coord(*)
      ! The dimensions of the variables flgray, array and jarray
      ! must be set equal to or greater than 15.
      elCount = noel - ofset
      uvar(1) = globalSdv(elCount,npt,1)
      uvar(2) = globalSdv(elCount,npt,2)
      uvar(3) = globalSdv(elCount,npt,3)
      uvar(4) = globalSdv(elCount,npt,4)
      uvar(5) = globalSdv(elCount,npt,5)
      uvar(6) = globalSdv(elCount,npt,6)
      uvar(7) = globalSdv(elCount,npt,7)
      uvar(8) = globalSdv(elCount,npt,8)
      uvar(9) = globalSdv(elCount,npt,9)
      uvar(10) = globalSdv(elCount,npt,10)
      uvar(11) = globalSdv(elCount,npt,11)
      uvar(12) = globalSdv(elCount,npt,12)
      uvar(13) = globalSdv(elCount,npt,13)
      return
      end subroutine uvarm
C!======================================================================
      SUBROUTINE UEL(RHS,AMATRX,SVARS,ENERGY,NDOFEL,NRHS,NSVARS,
     1 PROPS,NPROPS,COORDS,MCRD,NNODE,U,DU,V,A,JTYPE,TIME,DTIME,
     2 KSTEP,KINC,JELEM,PARAMS,NDLOAD,JDLTYP,ADLMAG,PREDEF,NPREDF,
     3 LFLAGS,MLVARX,DDLMAG,MDLOAD,PNEWDT,JPROPS,NJPROP,PERIOD)
      use global
      INCLUDE 'ABA_PARAM.INC'
      Dimension RHS(MLVARX,*),AMATRX(NDOFEL,NDOFEL),PROPS(*),
     1 SVARS(*),ENERGY(8),COORDS(MCRD,NNODE),U(NDOFEL),
     2 DU(MLVARX,*),V(NDOFEL),A(NDOFEL),TIME(2),PARAMS(*),
     3 JDLTYP(MDLOAD,*),ADLMAG(MDLOAD,*),DDLMAG(MDLOAD,*),
     4 PREDEF(2,NPREDF,NNODE),LFLAGS(*),JPROPS(*)
    !
    !       Variables that must be computed in this routine
    !       RHS(i)                     Right hand side vector.  In EN234_FEA the dimensions are always RHS(MLVARX,1)
    !       AMATRX(i,j)                Stiffness matrix d RHS(i)/ d DU(j)
    !       SVARS(1:NSVARS)            Element state variables.  Must be updated in this routine
    !       ENERGY(1:8)
    !                                  Energy(1) Kinetic Energy
    !                                  Energy(2) Elastic Strain Energy
    !                                  Energy(3) Creep Dissipation
    !                                  Energy(4) Plastic Dissipation
    !                                  Energy(5) Viscous Dissipation
    !                                  Energy(6) Artificial strain energy
    !                                  Energy(7) Electrostatic energy
    !                                  Energy(8) Incremental work done by loads applied to the element
    !       PNEWDT                     Allows user to control ABAQUS time increments.
    !                                  If PNEWDT<1 then time step is abandoned and computation is restarted with
    !                                  a time increment equal to PNEWDT*DTIME
    !                                  If PNEWDT>1 ABAQUS may increase the time increment by a factor PNEWDT
    !
    !       Variables provided for information
    !       NDOFEL                     Total # DOF for the element
    !       NRHS                       Dimension variable
    !       NSVARS                     Total # element state variables
    !       PROPS(1:NPROPS)            User-specified properties of the element
    !       NPROPS                     No. properties
    !       JPROPS(1:NJPROPS)          Integer valued user specified properties for the element
    !       NJPROPS                    No. integer valued properties
    !       COORDS(i,N)                ith coordinate of Nth node on element
    !       MCRD                       Maximum of (# coords,minimum of (3,#DOF)) on any node
    !       U                          Vector of DOF at the end of the increment
    !       DU                         Vector of DOF increments
    !       V                          Vector of velocities (defined only for implicit dynamics)
    !       A                          Vector of accelerations (defined only for implicit dynamics)
    !       TIME(1:2)                  TIME(1)   Current value of step time
    !                                  TIME(2)   Total time
    !       DTIME                      Time increment
    !       KSTEP                      Current step number (always 1 in EN234_FEA)
    !       KINC                       Increment number
    !       JELEM                      User assigned element number in ABAQUS (internally assigned in EN234_FEA)
    !       PARAMS(1:3)                Time increment parameters alpha, beta, gamma for implicit dynamics
    !       NDLOAD                     Number of user-defined distributed loads defined for this element
    !       JDLTYP(1:NDLOAD)           Integers n defining distributed load types defined as Un or (if negative) UnNU in input file
    !       ADLMAG(1:NDLOAD)           Distributed load magnitudes
    !       DDLMAG(1:NDLOAD)           Increment in distributed load magnitudes
    !       PREDEF(1:2,1:NPREDF,1:NNODE)   Predefined fields.
    !       PREDEF(1,...)              Value of predefined field
    !       PREDEF(2,...)              Increment in predefined field
    !       PREDEF(1:2,1,k)            Value of temperature/temperature increment at kth node
    !       PREDEF(1:2,2:NPREDF,k)     Value of user defined field/field increment at kth node (not used in EN234FEA)
    !       NPREDF                     Number of predefined fields (1 for en234FEA)
    !       LFLAGS                     Control variable
    !       LFLAGS(1)                  Defines procedure type
    !       LFLAGS(2)                  0 => small displacement analysis  1 => Large displacement (NLGEOM option)
    !       LFLAGS(3)                   1 => Subroutine must return both RHS and AMATRX (always true in EN234FEA)
    !                                   2 => Subroutine must return stiffness AMATRX = -dF/du
    !                                   3 => Subroutine must return daming matrix AMATRX = -dF/dudot
    !                                   4 => Subroutine must return mass matrix AMATRX = -dF/duddot
    !                                   5 => Define the RHS only
    !                                   6 => Define the mass matrix for the initial acceleration calculation
    !                                   100 => Define perturbation quantities for output
    !       LFLAGS(4)                   0 => General step   1 => linear perturbation step
    !       LFLAGS(5)                   0 => current approximation to solution based on Newton correction; 1 => based on extrapolation
    !       MLVARX                      Dimension variable (equal to NDOFEL in EN234FEA)
    !       PERIOD                      Time period of the current step
    !
      Parameter MAXINTPS = 27
      Dimension a1(3*NNODE,MAXINTPS)  
      Dimension a1bar(3*NNODE,1)      
      Dimension a2(3*NNODE,3*NNODE,MAXINTPS)
      Dimension a2bar(3*NNODE,3*NNODE)
      Dimension Bphi(3,NNODE,MAXINTPS)       ! Electric field-potential matrix    
      Dimension Bu(6,3*NNODE,MAXINTPS)
      Dimension Bubar(6,3*NNODE)  
      Dimension C(3,3,MAXINTPS)       
      Dimension Cbar(3,3)             
      Dimension Cbarinv(3,3)          
      Dimension Cb_phiphi(3,3)               ! Material tangent modulus relating Electric displacement and electric field  
      Dimension Cb_phiu(3,3,3)               ! Material tangent modulus relating Electric displacement with strain
      Dimension Cb_uphi(3,3,3)               ! Material tangent modulus relating Stress with electric field
      Dimension Cb_uu(3,3,3,3) 
      Dimension Cb_uu_aniso(3,3,3,3) 
      Dimension CiEtpCi(3,3,3)           
      Dimension Cinv(3,3)             
      Dimension CistpCi(3,3,3,3)      
      Dimension CitpCi(3,3,3,3)       
      Dimension CitpEd(3,3,3)       
      Dimension CitpSc(3,3,3,3)     
      Dimension CitpSv(3,3,3,3)     
      Dimension CitpU(3,3,3,3)  
      Dimension Dc(6,6)        	
      Dimension dCiEdC(3,3,3)       
      Dimension dCiEtpCiEdC(3,3,3,3)  
      Dimension dCiEtpCiEdE(3,3,3)  
      Dimension dCinv(3,3,3,3)      
      Dimension detF(MAXINTPS)        
      Dimension dNdX(NNODE,3,MAXINTPS)
      Dimension dNdxi(NNODE,3)        
      Dimension dtmIJ(MAXINTPS)       
      Dimension dudX(3,3)             
      Dimension E_Disp(3,1)                  ! Electric displacement    
      Dimension E_field(3,MAXINTPS)          ! Electric field 
      Dimension EdtpCi(3,3,3)       
      Dimension EtpE(3,3)                       
      Dimension F(3,3)        
      Dimension F_n(3,3,MAXINTPS)
      Dimension Fbar(3,3)        
      Dimension Fe_phi(NNODE,1)       
      Dimension Fi_u(3*NNODE,1)       
      Dimension Fi_phi(NNODE,1)  
      Dimension fibre(3,2)     
      Dimension Gamma(2)
      Dimension gc(3*NNODE,3*NNODE)   
      Dimension S_bar(3,3)            
      Dimension S_bar_v(6,1)          
      Dimension SF(NNODE)             
      Dimension Sb_aniso(3,3)
      Dimension Sb_coup(3,3)                 ! Coupled part of S_bar        
      Dimension Sb_hyp(3,3)           
      Dimension Sb_vis(3,3)                  ! viscous part of S_bar        
      Dimension SN(3,3)                      ! Nominal stress
      Dimension SctpCi(3,3,3,3)     
      Dimension SvtpCi(3,3,3,3)     
      Dimension tau(3)                
      Dimension TSM_G(3*NNODE,3*NNODE)  
      Dimension TSM_phiphi(NNODE,NNODE) ! Tangent Stiffness matrix related to  electric et field
      Dimension TSM_phiu(NNODE,3*NNODE) ! "
      Dimension TSM_uphi(3*NNODE,NNODE) ! Tangent Stiffness matrix related to coupling between two fields
      Dimension TSM_uu(3*NNODE,3*NNODE) 
      Dimension UnitMat(3,3)     
      Dimension UtpCi(3,3,3,3)          
      Dimension UtpU(3,3,3,3)           
      Dimension vmu(3)                
      Dimension w(MAXINTPS)           
      Dimension xi(3,MAXINTPS)  
      Parameter ZERO     = 0.d0
      Parameter ONE      = 1.d0
      Parameter TWO      = 2.d0
      Parameter THREE    = 3.d0
      Parameter FOUR     = 4.d0
      Parameter FIVE     = 5.d0
      Parameter SIX      = 6.d0
      Parameter EIGHT    = 8.d0
      Parameter THIRD    = 1.d0/3.d0
      Parameter TWOTHIRD = 2.d0/3.d0
      Parameter HALF     = 1.d0/2.d0
      Parameter ngsdv    = 13
C!    Internal variables for viscoelastic behavior
C!    SVARS 18 per node and 144 per element
C!    SVARS  1 to 6  => A1
C!    SVARS  7 to 12 => A2
C!    SVARS 13 to 18 => A3
C!    SVARS 145 to 192 stores nominal stress 
C!    6 values per element, stores it in voigt form
C!  Input Properties====================================================
      EP       = PROPS(1)  ! Electric Permitivity (Farad/m)
      REP      = PROPS(2)  ! Relative Electric Permittivity (Ratio)
      c1       = PROPS(3)  ! Yeoh Coefficient C1 (Pa)
      c2       = PROPS(4)  ! Yeoh Coefficient C2 (Pa)
      c3       = PROPS(5)  ! Yeoh Coefficient C3 (Pa)
      vmu(1)   = PROPS(6)  ! Viscoelastic Parameters (Pa)
      tau(1)   = PROPS(7)  ! (Sec)
      vmu(2)   = PROPS(8)  ! (Pa)
      tau(2)   = PROPS(9)  ! (Sec)
      vmu(3)   = PROPS(10) ! (Pa)
      tau(3)   = PROPS(11) ! (Sec)
      Bulk_mod = PROPS(12) ! Bulk Modulus (Pa)
      ak1       = PROPS(13)
      ak2       = PROPS(14)
      Gamma(1) = PROPS(15) ! First fibre orientation in XY plane
      ! Gamma(2) = PROPS(16) ! Second fibre orientation in XY plane
      NINTP    = JPROPS(1) ! Number of integration points
      numelem  = JPROPS(2) ! Number of elements
      ofset    = JPROPS(3)  
      if(jelem .eq. 1 .and. KSTEP .eq.1 .and. KINC .eq.1) then
        write(*,*) 'PROPS',PROPS(1:NPROPS)
        write(*,*) 'JPROPS',JPROPS(1:NJPROP)
      end if
      ! Write(*,*)"started"
      ! Allocate memory for the globalSdv's used for viewing
      ! results on the dummy mesh
      if(.not.allocated(globalSdv)) then  
         allocate(globalSdv(numElem,nIntp,ngSdv),stat=ierr)
         if(ierr.ne.0) then
            write(*,*) '//////////////////////////////////////////////'
            write(*,*) 'error when allocating globalSdv'
            write(*,*) '//////////////////////////////////////////////'
            write(*,*) '   stat=',ierr
            write(*,*) '  ngSdv=',ngSdv
            write(*,*) '   nInt=',nIntp
            write(*,*) 'numElem=',numElem
            write(*,*) '  nNode=',nNode
            write(*,*) 'lbound(globalSdv)',lbound(globalSdv)
            write(*,*) 'ubound(globalSdv)',ubound(globalSdv)
            write(*,*) '//////////////////////////////////////////////'
            write(80,*) '//////////////////////////////////////////////'
            write(80,*) 'error when allocating globalSdv'
            write(80,*) '//////////////////////////////////////////////'
            write(80,*) '   stat=',ierr
            write(80,*) '  ngSdv=',ngSdv
            write(80,*) '   nInt=',nIntp
            write(80,*) 'numElem=',numElem
            write(80,*) '  nNode=',nNode
            write(80,*) 'lbound(globalSdv)=',lbound(globalSdv)
            write(80,*) 'ubound(globalSdv)=',ubound(globalSdv)
            write(80,*) '//////////////////////////////////////////////'
            call xit
         endif
         write(*,*) '-------------------------------------------------'
         write(*,*) '----------- globalSDV ALLOCATED -----------------'
         write(*,*) '-------------------------------------------------'
         write(*,*) '---------- YOU PUT NUMBER OF ELEMENTS -----------'
         write(*,*) '---------- numElem=',numElem
         write(*,*) '-------------------------------------------------'
         write(*,*) '---------- YOU PUT NUMBER OF POINTS -------------'
         write(*,*) '---------- nIntp=',nIntp
         write(*,*) '-------------------------------------------------'
         write(*,*) '---------- YOU PUT NUMBER OF SDVs ---------------'
         write(*,*) '---------- ngSdv=',ngSdv
         write(*,*) '-------------------------------------------------'
      endif
C!  Initialize =========================================================
      a1bar    = ZERO
      a2bar    = ZERO
      barJ     = ZERO
      Vol      = ZERO
      w        = ZERO
      xi       = ZERO
      Call matrix_identity(UnitMat,3)
      AMATRX   = ZERO
      RHS(:,1) = ZERO
      if(KSTEP .eq. 1 .and. KINC .eq. 1) then
        SVARS(1:nsvars) = ZERO
        do k=1,24
          SVARS(6*k-5)=1.d0
          SVARS(6*k-4)=1.d0
          SVARS(6*k-3)=1.d0
        end do 
      end if
      fibre(1,1) = cos(gamma(1)) 
      fibre(2,1) = sin(gamma(1)) 
      fibre(3,1) = ZERO
      ! fibre(1,2) = cos(gamma(2)) 
      ! fibre(2,2) = sin(gamma(2)) 
      ! fibre(3,2) = ZERO
C!    !Set up integration points and weights
      Call intpts_3d(xi, w, NNODE, NINTP)
C!  Loop over Gauss points==============================================
      do ip = 1, NINTP
        Call Get_dNdxi_3(dNdxi, NNODE, xi(1,ip))
        Call Get_dNdx_3(dNdX(1,1,ip), COORDS, dNdxi,dtmIJ(ip), NNODE)
        Call Get_E_field(E_field(1,ip), dNdx(1,1,ip), U, NNODE, NDOFEL)
        Call Get_dudX(dudX, dNdX(1,1,ip), U, NNODE, NDOFEL, ZERO)
        Call Get_F(F, dudX)
        F_n(:,:,ip) = F
        Call m3det(detF(ip), F)    
        Call Get_C(C(1,1,ip), F)
        Call matinv3d(Cinv,C(1,1,ip))
        call Get_B(Bu(1,1,ip), Bphi(1,1,ip), F, dNdX(1,1,ip), NNODE)
        Call Get_a1(a1(1,ip), Bu(1,1,ip), Cinv, detF(ip), NNODE)
        Call Get_Dc(Dc, Cinv, TWO)
        Call Get_gc(gc, dNdX(1,1,ip), Cinv, NNODE, ZERO)       
        Call Get_a2(a2(1,1,ip), a1(1,ip), Bu(1,1,ip),
     1  Dc, gc, detF(ip), NNODE, ZERO)
        Call Get_Integrals(Vol, barJ, a1bar, a2bar, a1(1,ip),
     1  a2(1,1,ip), dtmIJ(ip), w(ip), detF(ip), NNODE)
      end do
      barJ       =  barJ/Vol
      a1bar      = a1bar/Vol
      a2bar      = a2bar/Vol
      write(*,*)"barJ",barJ
C!  Loop over Gauss points =============================================
      Cbar       = ZERO
      Bubar      = ZERO
      S_bar      = ZERO
      TSM_uu     = ZERO
      TSM_uphi   = ZERO
      TSM_phiu   = ZERO
      TSM_phiphi = ZERO
      Fi_u       = ZERO
      Fi_phi     = ZERO
      Fe_phi     = ZERO
      do ip = 1, NINTP
        barJbyJp2by3  = (barJ/detF(ip))**TWOTHIRD
        Call Get_Cbar(Cbar, C(1,1,ip), barJbyJp2by3)
        Call matinv3d(Cbarinv,Cbar)
C       ! Computing strain like internal variables
        Call Get_Av(SVARS((ip-1)*18+1), Cbar, tau, barJ,
     1   DTIME, ONE, TWOTHIRD)
        Call Get_Bubar(Bubar, Cbar, Bu(1,1,ip), a1(1,ip),
     1  a1bar, detF(ip), barJbyJp2by3, barJ, NNODE, TWO, THIRD)
        Call Get_S_hyp(Sb_hyp, Cbar, Cbarinv, UnitMat, barJ, c1, c2, c3,
     1  bulk_mod, ZERO, ONE, TWO, THREE, THIRD, HALF, TWOTHIRD)
        Call Get_S_vis(Sb_vis, Cbar, Cbarinv, vmu,
     1  SVARS((ip-1)*18+1), barJ, ZERO, TWOTHIRD, THIRD)
        Call Get_S_coup(Sb_coup, Cbarinv, E_field(1,ip), barJ, EP, REP,
     1  ZERO, HALF)
        Call Get_S_aniso(Sb_aniso, fibre, Cbar, ak1, ak2, ZERO, ONE,TWO)
        S_bar  = Sb_hyp + Sb_vis + Sb_coup + Sb_aniso
        Call Get_Fbar(Fbar, F_n(1,1,ip), barJ, detF(ip), THIRD)
        Call Get_SN(SN, S_bar, Fbar)
        Call save_S(SVARS(144+6*(ip-1)+1), SN)
        ! Save the state variables at this integ point in the
        !  global array used for plotting field output
        globalSdv(jelem,ip,1) = SVARS(144+6*(ip-1)+1)
        globalSdv(jelem,ip,2) = SVARS(144+6*(ip-1)+2)
        globalSdv(jelem,ip,3) = SVARS(144+6*(ip-1)+3)
        globalSdv(jelem,ip,4) = SVARS(144+6*(ip-1)+4)
        globalSdv(jelem,ip,5) = SVARS(144+6*(ip-1)+5)
        globalSdv(jelem,ip,6) = SVARS(144+6*(ip-1)+6)
        globalSdv(jelem,ip,7) = Sb_aniso(1,1)
        globalSdv(jelem,ip,8) = Sb_aniso(2,2)
        globalSdv(jelem,ip,9) = Sb_aniso(3,3)
        ! globalSdv(jelem,ip,9) = SVARS(144+6*ip+6)
        Call voigt_2_1(S_bar_v,S_bar)
        Call Get_E_Disp(E_disp, Cbarinv, E_field(1,ip), barJ, EP, REP,
     1  zero)
        Call Get_tensors(CitpCi, CistpCi,
     1  UtpCi, CitpU, UtpU,
     2  SvtpCi, CitpSv, EtpE,
     3  SctpCi, CitpSc, dCinv, dCiEdC, dCiEtpCiEdC, 
     4  CitpEd, dCiEtpCiEdE, EdtpCi, CiEtpE, UnitMat, 
     5  Cbar, Cbarinv, Sb_vis, Sb_coup, E_field(1,ip), E_disp, barJ,
     6  U1bar, se_hyp_I1b, se_hyp_I1bI1b, c1, c2, c3, ZERO,
     7  TWO, THREE, SIX, HALF, TWOTHIRD)
        Call Get_C_uu(Cb_uu, Cbar, SvtpCi, CitpSv, SVARS((ip-1)*18+1),
     1  CitpCi, CistpCi, SctpCi, CitpSc, dCiEtpCiEdC, 
     2  UtpCi, CitpU, UtpU, CiEtpE, vmu, tau,
     3  barJ, U1bar, se_hyp_I1b, se_hyp_I1bI1b, Bulk_mod, EP, REP, 
     4  DTIME, ZERO, ONE, TWO, FOUR, THIRD, HALF, TWOTHIRD)
        Call Get_C_uu_aniso(Cb_uu_aniso, fibre, Cbar, ak1, ak2, ZERO,
     1  ONE, TWO, FOUR)
        Cb_uu = Cb_uu + Cb_uu_aniso
        globalSdv(jelem,ip,10) = Cb_uu_aniso(1,1,1,1)
        globalSdv(jelem,ip,11) = Cb_uu_aniso(2,2,2,2)
        globalSdv(jelem,ip,12) = Cb_uu_aniso(3,3,3,3)
        Call Get_C_uphi(Cb_uphi, CitpEd, dCiEtpCiEdE,
     1  barJ, EP, REP)
        Call Get_C_phiu(Cb_phiu, dCiEdC, EdtpCi, barJ,
     1  EP, REP, TWO)
        Call Get_C_phiphi(Cb_phiphi, Cbarinv, barJ, EP, REP)
        Call Get_F_int(Fi_u, Fi_phi, Bubar, S_bar_v, Bphi(1,1,ip), 
     1  E_Disp, w(ip), dtmIJ(ip), NNODE)
        Call Get_TSM_G(TSM_G, dNdX(1,1,ip), S_bar, a1bar, a1(1,ip), 
     1  S_bar_v, Bubar, a2bar, a2(1,1,ip), Cbar, detF(ip), barJbyJp2by3,
     2  barJ, NNODE, ZERO, TWO, FIVE, THIRD, TWOTHIRD)
        Call Get_TSM(TSM_uu, TSM_uphi, TSM_phiu, TSM_phiphi, Cb_uu,
     1  Cb_uphi, Cb_phiu, Cb_phiphi, Bubar,
     2  Bphi(1,1,ip), TSM_G, w(ip), dtmIJ(ip), NNODE)
      end do
C     ! Computing External forces
      if(NDLOAD .GE. 1) then
        call Get_F_ext(Fe_phi, NDLOAD, MDLOAD, JDLTYP, ADLMAG,
     1  COORDS, NNODE)
      end if
C!  Storing in RHS and AMATRX ==========================================
      if(LFLAGS(3) .eq. 1 .or. LFLAGS(3) .eq. 2) then
        do j = 1,4*NNODE
          if (Mod(j,4) .eq. 0)then
            do i = 1,4*NNODE
              if (Mod(i,4) .eq. 0) then
                AMATRX(i,j) = TSM_phiphi(i/4,j/4)
              else
                ii = i - i/4
                AMATRX(i,j) = TSM_uphi(ii,j/4)
              end if
            end do
          else
            jj = j-j/4
            do i = 1,4*NNODE
              if (Mod(i,4) .eq. 0)then
                AMATRX(i,j) = TSM_phiu(i/4,jj)
              else
                ii = i - i/4
               AMATRX(i,j) = TSM_uu(ii,jj)
              end if
            end do
          endif
        end do
      end if
      if(LFLAGS(3) .eq. 1 .or. LFLAGS(3) .eq. 5) then
        do j = 1,4*NNODE
          if (Mod(j,4) .eq. 0)then
            RHS(j,1)    =-Fi_phi(j/4,1)+ Fe_phi(j/4,1)
          else
            jj = j-j/4
            RHS(j,1)    = -Fi_u(jj,1)
          endif
        end do
      end if
      ! write(*,*)"end of code"
      return
      END SUBROUTINE UEL
C!  INTPTS_3D ==========================================================
      SUBROUTINE intpts_3d(xi, w, knode, npoints)
      INCLUDE 'ABA_PARAM.INC'
      Dimension xi(3,27)
      Dimension w(27)
      ! Local variables
      Dimension x1D(3)
      Dimension w1D(3)
      x1D = 0.d0
      w1D = 0.d0
      ! Integration points for 3d elements
      if(knode .eq. 4 .or. knode .eq. 10)then
        if(npoints .eq. 1) then
          xi(1,1) = 0.25d0
          xi(2,1) = 0.25d0
          xi(3,1) = 0.25d0
          w(1)    = 1.D0/6.D0
        elseif(npoints .eq. 4)then
          xi(1,1) = 0.58541020d0
          xi(2,1) = 0.13819660d0
          xi(3,1) = xi(2,1)
          xi(1,2) = xi(2,1)
          xi(2,2) = xi(1,1)
          xi(3,2) = xi(2,1)
          xi(1,3) = xi(2,1)
          xi(2,3) = xi(2,1)
          xi(3,3) = xi(1,1)
          xi(1,4) = xi(2,1)
          xi(2,4) = xi(2,1)
          xi(3,4) = xi(2,1)
          w(1:4)  = 1.D0/24.D0
        endif
      elseif(knode .eq. 8 .or. knode .eq. 20)then
        if (npoints .eq. 1) then
          xi(1,1) = 0.D0
          xi(2,1) = 0.D0
          xi(3,1) = 0.D0
          w(1)    = 8.D0
        elseif (npoints .eq. 8)then
          x1D(1) = -0.5773502692d0
          x1D(2) =  0.5773502692d0
          do k = 1,2
            do j = 1,2
              do i = 1,2
                n       = 4*(k-1) + 2*(j-1) + i
                xi(1,n) = x1D(i)
                xi(2,n) = x1D(j)
                xi(3,n) = x1D(k)
              end do
            end do
          end do
          w(1:8) = 1.D0
        elseif(npoints .eq. 27)then
          x1D(1) = -0.7745966692d0
          x1D(2) = 0.d0
          x1D(3) = 0.7745966692d0
          w1D(1) = 0.5555555555D0
          w1D(2) = 0.888888888D0
          w1D(3) = 0.55555555555D0
          do k = 1,3
            do j = 1,3
              do i = 1,3
                n       = 9*(k-1) + 3*(j-1) + i
                xi(1,n) = x1D(i)
                xi(2,n) = x1D(j)
                xi(3,n) = x1D(k)
                w(n)    = w1D(i)*w1D(j)*w1D(k)
              end do
            end do
          end do
        endif
      endif
      return
      END SUBROUTINE intpts_3d
C!  SHAPE FUNCTION DERIVATIVES =========================================
      SUBROUTINE Get_dNdxi_3(dNdxi, NNODE, xi)
      ! Returns Shape functions derivatives w.r.t. Isoparaametric coordinates
      INCLUDE 'ABA_PARAM.INC'
      Dimension dNdxi(NNODE,3)
      Dimension xi(3)
      dNdxi         = 0.D0
      if(NNODE .eq. 4)then
        dNdxi(1,1)  =  1.D0
        dNdxi(2,2)  =  1.D0
        dNdxi(3,3)  =  1.D0
        dNdxi(4,1)  = -1.D0
        dNdxi(4,2)  = -1.D0
        dNdxi(4,3)  = -1.D0
      elseif(NNODE .eq. 10)then
        xi4         =  1.D0-xi(1)-xi(2)-xi(3)
        dNdxi(1,1)  =  (4.D0*xi(1)-1.D0)
        dNdxi(2,2)  =  (4.D0*xi(2)-1.D0)
        dNdxi(3,3)  =  (4.D0*xi(3)-1.D0)
        dNdxi(4,1)  = -(4.D0*xi4-1.D0)
        dNdxi(4,2)  = -(4.D0*xi4-1.D0)
        dNdxi(4,3)  = -(4.D0*xi4-1.D0)
        dNdxi(5,1)  =  4.D0*xi(2)
        dNdxi(5,2)  =  4.D0*xi(1)
        dNdxi(6,2)  =  4.D0*xi(3)
        dNdxi(6,3)  =  4.D0*xi(2)
        dNdxi(7,1)  =  4.D0*xi(3)
        dNdxi(7,3)  =  4.D0*xi(1)
        dNdxi(8,1)  =  4.D0*(xi4-xi(1))
        dNdxi(8,2)  = -4.D0*xi(1)
        dNdxi(8,3)  = -4.D0*xi(1)
        dNdxi(9,1)  = -4.D0*xi(2)
        dNdxi(9,2)  =  4.D0*(xi4-xi(2))
        dNdxi(9,3)  = -4.D0*xi(2)
        dNdxi(10,1) = -4.D0*xi(3)*xi4
        dNdxi(10,2) = -4.D0*xi(3)
        dNdxi(10,3) =  4.D0*(xi4-xi(3))
      elseif(NNODE .eq. 8)then
        dNdxi(1,1)  = -(1.D0-xi(2))*(1.D0-xi(3))/8.D0
        dNdxi(1,2)  = -(1.D0-xi(1))*(1.D0-xi(3))/8.D0
        dNdxi(1,3)  = -(1.D0-xi(1))*(1.D0-xi(2))/8.D0
        dNdxi(2,1)  =  (1.D0-xi(2))*(1.D0-xi(3))/8.D0
        dNdxi(2,2)  = -(1.D0+xi(1))*(1.D0-xi(3))/8.D0
        dNdxi(2,3)  = -(1.D0+xi(1))*(1.D0-xi(2))/8.D0
        dNdxi(3,1)  =  (1.D0+xi(2))*(1.D0-xi(3))/8.D0
        dNdxi(3,2)  =  (1.D0+xi(1))*(1.D0-xi(3))/8.D0
        dNdxi(3,3)  = -(1.D0+xi(1))*(1.D0+xi(2))/8.D0
        dNdxi(4,1)  = -(1.D0+xi(2))*(1.D0-xi(3))/8.D0
        dNdxi(4,2)  =  (1.D0-xi(1))*(1.D0-xi(3))/8.D0
        dNdxi(4,3)  = -(1.D0-xi(1))*(1.D0+xi(2))/8.D0
        dNdxi(5,1)  = -(1.D0-xi(2))*(1.D0+xi(3))/8.D0
        dNdxi(5,2)  = -(1.D0-xi(1))*(1.D0+xi(3))/8.D0
        dNdxi(5,3)  =  (1.D0-xi(1))*(1.D0-xi(2))/8.D0
        dNdxi(6,1)  =  (1.D0-xi(2))*(1.D0+xi(3))/8.D0
        dNdxi(6,2)  = -(1.D0+xi(1))*(1.D0+xi(3))/8.D0
        dNdxi(6,3)  =  (1.D0+xi(1))*(1.D0-xi(2))/8.D0
        dNdxi(7,1)  =  (1.D0+xi(2))*(1.D0+xi(3))/8.D0
        dNdxi(7,2)  =  (1.D0+xi(1))*(1.D0+xi(3))/8.D0
        dNdxi(7,3)  =  (1.D0+xi(1))*(1.D0+xi(2))/8.D0
        dNdxi(8,1)  = -(1.D0+xi(2))*(1.D0+xi(3))/8.D0
        dNdxi(8,2)  =  (1.D0-xi(1))*(1.D0+xi(3))/8.D0
        dNdxi(8,3)  =  (1.D0-xi(1))*(1.D0+xi(2))/8.D0
      elseif(NNODE .eq. 20)then
        dNdxi(1,1)  =  (-(1.D0-xi(2))*(1.D0-xi(3))*(-xi(1)-xi(2)-xi(3)-
     1            2.D0)-(1.D0-xi(1))*(1.D0-xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(1,2)  =  (-(1.D0-xi(1))*(1.D0-xi(3))*(-xi(1)-xi(2)-xi(3)-
     1            2.D0)-(1.D0-xi(1))*(1.D0-xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(1,3)  =  (-(1.D0-xi(1))*(1.D0-xi(2))*(-xi(1)-xi(2)-xi(3)-
     1            2.D0)-(1.D0-xi(1))*(1.D0-xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(2,1)  =  ((1.D0-xi(2))*(1.D0-xi(3))*(xi(1)-xi(2)-xi(3)-
     1            2.D0)+(1.D0+xi(1))*(1.D0-xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(2,2)  =  (-(1.D0+xi(1))*(1.D0-xi(3))*(xi(1)-xi(2)-xi(3)-
     1            2.D0)-(1.D0+xi(1))*(1.D0-xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(2,3)  =  (-(1.D0+xi(1))*(1.D0-xi(2))*(xi(1)-xi(2)-xi(3)-
     1            2.D0)-(1.D0+xi(1))*(1.D0-xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(3,1)  =  ((1.D0+xi(2))*(1.D0-xi(3))*(xi(1)+xi(2)-xi(3)-
     1            2.D0)+(1.D0+xi(1))*(1.D0+xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(3,2)  =  ((1.D0+xi(1))*(1.D0-xi(3))*(xi(1)+xi(2)-xi(3)-
     1            2.D0)+(1.D0+xi(1))*(1.D0+xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(3,3)  =  (-(1.D0+xi(1))*(1.D0+xi(2))*(xi(1)+xi(2)-xi(3)-
     1            2.D0)-(1.D0+xi(1))*(1.D0+xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(4,1)  =  (-(1.D0+xi(2))*(1.D0-xi(3))*(-xi(1)+xi(2)-xi(3)-
     1            2.D0)-(1.D0-xi(1))*(1.D0+xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(4,2)  =  ((1.D0-xi(1))*(1.D0-xi(3))*(-xi(1)+xi(2)-xi(3)-
     1            2.D0)+(1.D0-xi(1))*(1.D0+xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(4,3)  =  (-(1.D0-xi(1))*(1.D0+xi(2))*(-xi(1)+xi(2)-xi(3)-
     1            2.D0)-(1.D0-xi(1))*(1.D0+xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(5,1)  =  (-(1.D0-xi(2))*(1.D0+xi(3))*(-xi(1)-xi(2)+xi(3)-
     1            2.D0)-(1.D0-xi(1))*(1.D0-xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(5,2)  =  (-(1.D0-xi(1))*(1.D0+xi(3))*(-xi(1)-xi(2)+xi(3)-
     1            2.D0)-(1.D0-xi(1))*(1.D0-xi(2))*(1.D0-xi(3)))/8.D0
        dNdxi(5,3)  =  ((1.D0-xi(1))*(1.D0-xi(2))*(-xi(1)-xi(2)+xi(3)-
     1            2.D0)+(1.D0-xi(1))*(1.D0-xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(6,1)  =  ((1.D0-xi(2))*(1.D0+xi(3))*(xi(1)-xi(2)+xi(3)-
     1            2.D0)+(1.D0+xi(1))*(1.D0-xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(6,2)  =  (-(1.D0+xi(1))*(1.D0+xi(3))*(xi(1)-xi(2)+xi(3)-
     1            2.D0)-(1.D0+xi(1))*(1.D0-xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(6,3)  =  ((1.D0+xi(1))*(1.D0-xi(2))*(xi(1)-xi(2)+xi(3)-
     1            2.D0)+(1.D0+xi(1))*(1.D0-xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(7,1)  =  ((1.D0+xi(2))*(1.D0+xi(3))*(xi(1)+xi(2)+xi(3)-
     1            2.D0)+(1.D0+xi(1))*(1.D0+xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(7,2)  =  ((1.D0+xi(1))*(1.D0+xi(3))*(xi(1)+xi(2)+xi(3)-
     1            2.D0)+(1.D0+xi(1))*(1.D0+xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(7,3)  =  ((1.D0+xi(1))*(1.D0+xi(2))*(xi(1)+xi(2)+xi(3)-
     1            2.D0)+(1.D0+xi(1))*(1.D0+xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(8,1)  =  (-(1.D0+xi(2))*(1.D0+xi(3))*(-xi(1)+xi(2)+xi(3)-
     1            2.D0)-(1.D0-xi(1))*(1.D0+xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(8,2)  =  ((1.D0-xi(1))*(1.D0+xi(3))*(-xi(1)+xi(2)+xi(3)-
     1            2.D0)+(1.D0-xi(1))*(1.D0+xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(8,3)  =  ((1.D0-xi(1))*(1.D0+xi(2))*(-xi(1)+xi(2)+xi(3)-
     1            2.D0)+(1.D0-xi(1))*(1.D0+xi(2))*(1.D0+xi(3)))/8.D0
        dNdxi(9,1)  = -2.D0*xi(1)*(1.D0-xi(2))*(1.D0-xi(3))/4.D0
        dNdxi(9,2)  = -(1.D0-xi(1)**2.D0)*(1.D0-xi(3))/4.D0
        dNdxi(9,3)  = -(1.D0-xi(1)**2.D0)*(1.D0-xi(2))/4.D0
        dNdxi(10,1) =  (1.D0-xi(2)**2.D0)*(1.D0-xi(3))/4.D0
        dNdxi(10,2) = -2.D0*xi(2)*(1.D0+xi(1))*(1.D0-xi(3))/4.D0
        dNdxi(10,3) = -(1.D0-xi(2)**2.D0)*(1.D0+xi(1))/4.D0
        dNdxi(11,1) = -2.D0*xi(1)*(1.D0-xi(2))*(1.D0-xi(3))/4.D0
        dNdxi(11,2) = -(1.D0-xi(1)**2.D0)*(1.D0-xi(3))/4.D0
        dNdxi(11,3) = -(1.D0-xi(1)**2.D0)*(1.D0-xi(2))/4.D0
        dNdxi(12,1) =  (1.D0-xi(2)**2.D0)*(1.D0-xi(3))/4.D0
        dNdxi(12,2) = -2.D0*xi(2)*(1.D0+xi(1))*(1.D0-xi(3))/4.D0
        dNdxi(12,3) = -(1.D0-xi(2)**2.D0)*(1.D0+xi(1))/4.D0
        dNdxi(13,1) = -2.D0*xi(1)*(1.D0-xi(2))*(1.D0+xi(3))/4.D0
        dNdxi(13,2) = -(1.D0-xi(1)**2.D0)*(1.D0+xi(3))/4.D0
        dNdxi(13,3) =  (1.D0-xi(1)**2.D0)*(1.D0-xi(2))/4.D0
        dNdxi(14,1) =  (1.D0-xi(2)**2.D0)*(1.D0+xi(3))/4.D0
        dNdxi(14,2) = -2.D0*xi(2)*(1.D0+xi(1))*(1.D0+xi(3))/4.D0
        dNdxi(14,3) =  (1.D0-xi(2)**2.D0)*(1.D0+xi(1))/4.D0
        dNdxi(15,1) = -2.D0*xi(1)*(1.D0-xi(2))*(1.D0+xi(3))/4.D0
        dNdxi(15,2) = -(1.D0-xi(1)**2.D0)*(1.D0+xi(3))/4.D0
        dNdxi(15,3) =  (1.D0-xi(1)**2.D0)*(1.D0-xi(2))/4.D0
        dNdxi(16,1) =  (1.D0-xi(2)**2.D0)*(1.D0+xi(3))/4.D0
        dNdxi(16,2) = -2.D0*xi(2)*(1.D0+xi(1))*(1.D0+xi(3))/4.D0
        dNdxi(16,3) =  (1.D0-xi(2)**2.D0)*(1.D0+xi(1))/4.D0
        dNdxi(17,1) = -(1.D0-xi(2))*(1.D0-xi(3)**2.D0)/4.D0
        dNdxi(17,2) = -(1.D0-xi(1))*(1.D0-xi(3)**2.D0)/4.D0
        dNdxi(17,3) = -xi(3)*(1.D0-xi(1))*(1.D0-xi(2))/2.D0
        dNdxi(18,1) =  (1.D0-xi(2))*(1.D0-xi(3)**2.D0)/4.D0
        dNdxi(18,2) = -(1.D0+xi(1))*(1.D0-xi(3)**2.D0)/4.D0
        dNdxi(18,3) = -xi(3)*(1.D0+xi(1))*(1.D0-xi(2))/2.D0
        dNdxi(19,1) =  (1.D0+xi(2))*(1.D0-xi(3)**2.D0)/4.D0
        dNdxi(19,2) =  (1.D0+xi(1))*(1.D0-xi(3)**2.D0)/4.D0
        dNdxi(19,3) = -xi(3)*(1.D0+xi(1))*(1.D0+xi(2))/2.D0
        dNdxi(20,1) = -(1.D0+xi(2))*(1.D0-xi(3)**2.D0)/4.D0
        dNdxi(20,2) =  (1.D0-xi(1))*(1.D0-xi(3)**2.D0)/4.D0
        dNdxi(20,3) = -xi(3)*(1.D0-xi(1))*(1.D0+xi(2))/2.D0
      endif
      return
      END SUBROUTINE Get_dNdxi_3
C!  Get_dNdx_3 =========================================================
      SUBROUTINE Get_dNdX_3(dNdX, COORDS, dNdxi, dtmIJ, NNODE)
C     ! Map derivatives of shape fns from xi-eta-zeta domain to X-Y-Z
      ! domain(reference configuration).
      INCLUDE 'ABA_PARAM.INC'
      Dimension dNdX(NNODE,3)
      Dimension COORDS(3,NNODE)
      Dimension dNdxi(NNODE,3)
      ! Local variables
      Dimension dXdxi(3,3)
      Dimension dxidX(3,3)
C     ! Calculate the mapping Jacobian matrix:
      dXdxi = 0.d0		  
      dXdxi = matmul(COORDS,dNdxi)
C     ! Calculate the inverse and the determinant of Jacobian
      call matinv3d(dxidX,dXdxi)
      dtmIJ = dXdxi(1,1)*(dXdxi(2,2)*dXdxi(3,3)-dXdxi(3,2)*dXdxi(2,3))-
     1        dXdxi(1,2)*(dXdxi(2,1)*dXdxi(3,3)-dXdxi(2,3)*dXdxi(3,1))+
     2        dXdxi(1,3)*(dXdxi(2,1)*dXdxi(3,2)-dXdxi(3,1)*dXdxi(2,2))
C!    Convert shape function derivatives to derivatives wrt global coords
      dNdX = matmul(dNdxi,dxidX)
      return
      END SUBROUTINE Get_dNdX_3
C!  E_field ============================================================
      SUBROUTINE Get_E_field(E_field, dNdX, U, NNODE, NDOFEL)
      INCLUDE 'ABA_PARAM.INC'
      Dimension E_field(3,1)     ! Electric field
      Dimension dNdX(NNODE,3)    ! Derivative of shape function w.r.t x
      Dimension U(NDOFEL)
      do j = 1, 3
        E_field(j,1)   = 0.D0
        do k = 1, NNODE
          E_field(j,1) = E_field(j,1) - dNdX(k,j)*U(4*k)
        end do
      end do
      return
      END SUBROUTINE Get_E_field
C!  dudX ===============================================================
      SUBROUTINE Get_dudX(dudX, dNdX, U, NNODE, NDOFEL, ZERO)
      INCLUDE 'ABA_PARAM.INC'
      Dimension dudX(3,3)            ! Derivative of u w.r.t X-Y-Z
      Dimension dNdX(NNODE,3)        ! Derivative of N w.r.t X-Y-Z
      Dimension U(NDOFEL)
      ! Local variable
      Dimension Temp(3,3)
      dudX = ZERO
      do k = 1, NNODE
        Call vector_dyad(Temp, U(4*k-3:4*k-1), 3, dNdX(k,:), 3)
        dudX = dudX + Temp
      end do
      return
      END SUBROUTINE Get_dudX
C!  F ==================================================================
      SUBROUTINE Get_F(F, dudX)
      INCLUDE 'ABA_PARAM.INC'
      Dimension F(3,3)               ! Deformation Gradient
      Dimension dudX(3,3)            ! Derivative of u w.r.t x
      Call matrix_identity(F,3)
      F = F + dudX
      return
      END SUBROUTINE Get_F
C!  C ==================================================================
      SUBROUTINE Get_C(C, F)
      INCLUDE 'ABA_PARAM.INC'
      Dimension C(3,3)               ! Right Cauchy Green tensor
      Dimension F(3,3)               ! Deformation Gradient
      C = Matmul(Transpose(F),F)
      return
      END SUBROUTINE Get_C
C!  Bu,phi =============================================================
      SUBROUTINE Get_B(Bu, Bphi, F, dNdX, NNODE)
      INCLUDE 'ABA_PARAM.INC'
      Dimension Bu(6,3*NNODE)        ! Strain-displacement matrix
      Dimension Bphi(3,NNODE)        ! Strain-displacement matrix equivalent in Electric dispalcement-potential
      Dimension F(3,3)               ! Deformation Gradient
      Dimension dNdX(NNODE,3)        ! Derivative of shape function w.r.t x
      do k = 1, NNODE
C!      eq. 44,45
        Bu(1,3*k-2) = F(1,1)*dNdX(k,1)
        Bu(2,3*k-2) = F(1,2)*dNdX(k,2)
        Bu(3,3*k-2) = F(1,3)*dNdX(k,3)
        Bu(1,3*k-1) = F(2,1)*dNdX(k,1)
        Bu(2,3*k-1) = F(2,2)*dNdX(k,2)
        Bu(3,3*k-1) = F(2,3)*dNdX(k,3)
        Bu(1,3*k)   = F(3,1)*dNdX(k,1)
        Bu(2,3*k)   = F(3,2)*dNdX(k,2)
        Bu(3,3*k)   = F(3,3)*dNdX(k,3)
        Bu(4,3*k-2) = (F(1,1)*dNdX(k,2) + F(1,2)*dNdX(k,1))
        Bu(5,3*k-2) = (F(1,3)*dNdX(k,1) + F(1,1)*dNdX(k,3))
        Bu(6,3*k-2) = (F(1,2)*dNdX(k,3) + F(1,3)*dNdX(k,2))
        Bu(4,3*k-1) = (F(2,1)*dNdX(k,2) + F(2,2)*dNdX(k,1))
        Bu(5,3*k-1) = (F(2,3)*dNdX(k,1) + F(2,1)*dNdX(k,3))
        Bu(6,3*k-1) = (F(2,2)*dNdX(k,3) + F(2,3)*dNdX(k,2))
        Bu(4,3*k)   = (F(3,1)*dNdX(k,2) + F(3,2)*dNdX(k,1))
        Bu(5,3*k)   = (F(3,3)*dNdX(k,1) + F(3,1)*dNdX(k,3))
        Bu(6,3*k)   = (F(3,2)*dNdX(k,3) + F(3,3)*dNdX(k,2))
C!      eq. 49_2
        Bphi(1,k)   = -dNdx(k,1)
        Bphi(2,k)   = -dNdx(k,2)
        Bphi(3,k)   = -dNdx(k,3)
      end do
      return
      END SUBROUTINE Get_B
C!  a1 =================================================================
      SUBROUTINE Get_a1(a1, Bu, Cinv, detF, NNODE)
      INCLUDE 'ABA_PARAM.INC'
      Dimension a1(3*NNODE,1)               ! Temp
      Dimension Bu(6,3*NNODE)               ! Strain-displacement matrix
      Dimension Cinv(3,3)
      !Local variables
      Dimension Cinv_v(6,1)                 ! Cinv tensor in voigt notation
      Call voigt_2_1(Cinv_v, Cinv)
      a1 = detF*Matmul(Transpose(Bu),Cinv_v)
      return
      END SUBROUTINE Get_a1
C!  Dc =================================================================
      SUBROUTINE Get_Dc(Dc, Cinv, TWO)
      INCLUDE 'ABA_PARAM.INC'
      Dimension Dc(6,6)                     ! Voigt form of Cinvt
      Dimension Cinv(3,3)                   ! inverse of the Right Cauchy Green tensor
      !Local variable
      Dimension Cinvt(3,3,3,3)              ! Tensor operation of Cinv with Cinv
      Call tensor_stp(Cinvt, Cinv, Cinv)
      Call voigt_4_2(Dc, Cinvt)
      Dc = TWO*Dc
      return
      END SUBROUTINE Get_Dc
C!  gc =================================================================
      SUBROUTINE Get_gc(gc, dNdX, Cinv, NNODE, ZERO)
      INCLUDE 'ABA_PARAM.INC'
      Dimension gc(3*NNODE,3*NNODE)         ! Geometric Tangent stiffness matrix
      Dimension dNdX(NNODE,3)               ! Derivative of shape function w.r.t x
      Dimension Cinv(3,3)                   ! inverse of the Right Cauchy Green tensor
      gc = ZERO
      do i = 1, NNODE
        do j = 1, NNODE
          temp = ZERO
          do k = 1,3
            do l = 1,3
              temp =  temp+dNdX(i,k)*Cinv(k,l)*dNdX(j,l)
            end do
          end do
          do m = 1,3
            gc(3*(i-1)+m,3*(j-1)+m) = temp
          end do
        end do
      end do
      return
      END SUBROUTINE Get_gc
C!  a2 =================================================================
      SUBROUTINE Get_a2(a2, a1, Bu, Dc, gc, detF, NNODE, ZERO)
      INCLUDE 'ABA_PARAM.INC'
      Dimension a2(3*NNODE,3*NNODE)         ! Temp
      Dimension a1(3*NNODE,1)               ! Temp
      Dimension Bu(6,3*NNODE)               ! Strain-displacement matrix
      Dimension Dc(6,6)                     ! Voigt form of Cinvt
      Dimension gc(3*NNODE,3*NNODE)         ! Geometric Tangent stiffness matrix
      ! a_2 eq. 76_2
      ! a2 = Term1 + Term2 + gc
      ! Term1
      a2  = Matmul(a1,Transpose(a1))/detF
      a2  = a2-detF*Matmul(Matmul(Transpose(Bu),Dc),Bu)
      ! Term 3
      a2 = a2 + detF*gc
      return
      END SUBROUTINE Get_a2
C!  Get Integrals ======================================================
      SUBROUTINE Get_Integrals(Vol, barJ, a1bar, a2bar, a1, a2, dtmIJ,
     1 w, detF, NNODE)
      INCLUDE 'ABA_PARAM.INC'
      Dimension a1bar(3*NNODE,1)      
      Dimension a2bar(3*NNODE,3*NNODE)
      Dimension a1(3*NNODE,1)         
      Dimension a2(3*NNODE,3*NNODE)   
      Vol    = Vol   +      dtmIJ*w
      barJ   = barJ  + detF*dtmIJ*w
      a1bar  = a1bar + a1  *dtmIJ*w
      a2bar  = a2bar + a2  *dtmIJ*w
      return
      END SUBROUTINE Get_Integrals
C!  Get Cbar============================================================
      SUBROUTINE Get_Cbar(Cbar, C, barJbyJp2by3)
      INCLUDE 'ABA_PARAM.INC'
      Dimension Cbar(3,3)
      Dimension C(3,3)
      Cbar  = barJbyJp2by3*C
      return
      END SUBROUTINE Get_Cbar
C!  Av==================================================================
      SUBROUTINE Get_Av(Av, C, tau, detF,
     1 DTIME, ONE, TWOTHIRD)
      INCLUDE 'ABA_PARAM.INC'
      Dimension Av(6,3)
      Dimension C(3,3)
      Dimension tau(3)
      ! Local Variables
      Dimension Cdisinv(3,3)
      Dimension Cdis(3,3)
      Dimension Cdisinv_v(6)
      Cdis = detF**(-TWOTHIRD)*C
      Call matinv3d(Cdisinv,Cdis)
      Call voigt_2_1(Cdisinv_v, Cdisinv)
      do i = 1, 3
        frac = ONE/(ONE+DTIME/tau(i))
        do j = 1, 6
          Av(j,i) = (DTIME/tau(i))*frac*Cdisinv_v(j) +frac*Av(j,i)
        enddo
      end do
      return
      END SUBROUTINE Get_Av
C!  Get Bubar ==========================================================
      SUBROUTINE Get_Bubar(Bubar, Cbar, Bu, a1,
     1 a1bar, detF, barJbyJp2by3, barJ, NNODE, TWO, THIRD)
      INCLUDE 'ABA_PARAM.INC'
      Dimension Bubar(6,3*NNODE)            ! Modified strain displacement matrix
      Dimension Cbar(3,3)
      Dimension Bu(6,3*NNODE)               ! Strain-displacement matrix
      Dimension a1(3*NNODE,1)
      Dimension a1bar(3*NNODE,1)     
      !Local variables
      Dimension Cbar_v(6,1)                 ! Cbar in voigt notation written in matrix format
      call voigt_2_1(Cbar_v,Cbar)
      Cbar_v(4:6,1) = TWO*Cbar_v(4:6,1)
C!    ! eq. 48_2
      Bubar = barJbyJp2by3*Bu + THIRD*
     1        Matmul(Cbar_v,(Transpose(a1bar)/barJ-Transpose(a1)/detF))
      return        
      END SUBROUTINE Get_Bubar
C!  Get Sb_hyp =========================================================
      SUBROUTINE Get_S_hyp(S_hyp, C, Cinv, UnitMat, detF, c1, c2, c3,
     1 bulk_mod, ZERO, ONE, TWO, THREE, THIRD, HALF, TWOTHIRD)
      INCLUDE 'ABA_PARAM.INC'
      Dimension S_hyp(3,3)
      Dimension S_vol(3,3)
      Dimension C(3,3)
      Dimension Cinv(3,3)
      Dimension UnitMat(3,3)
      S_hyp = ZERO
      Call tensor_dot(U1bar, C, UnitMat, 3, 3)
      U1bar      = detF**(-TWOTHIRD)*U1bar
C!  for Neo hookean model
    !  S_hyp = TWO*c1*(detF**(-TWOTHIRD)*UnitMat-THIRD*U1bar*Cinv) + 
    ! 1 (Bulk_mod/TWO)*detF*(detF-ONE)*Cinv
C!  for Yeoh hyperelastic model
      se_hyp_I1b  = c1 + TWO*c2*(U1bar-THREE) +
     1                 THREE*c3*(U1bar-THREE)**TWO
      S_hyp =  TWO*se_hyp_I1b*(detF**(-TWOTHIRD)*UnitMat-THIRD*U1bar
     2         *Cinv)
      S_vol =  bulk_mod*HALF*(detF**TWO-ONE)*Cinv 
      write(*,*)"S_hyp",S_hyp(1,1)
      write(*,*)"S_vol",S_vol(1,1)
      S_hyp = S_hyp + S_vol
      return
      END SUBROUTINE Get_S_hyp
C!  Get S_vis===========================================================
      SUBROUTINE Get_S_vis(S_vis, C, Cinv, vmu,
     1 Av, detF, ZERO, TWOTHIRD, THIRD)
      INCLUDE 'ABA_PARAM.INC'
      ! Can be used for both S_vis and bar(S_vis)
      Dimension S_vis(3,3)
      Dimension C(3,3)
      Dimension Cinv(3,3)
      Dimension vmu(3)
      Dimension Av(6,3)
      ! Local variables
      Dimension Avi(3,3)
      Dimension sV1(3,3)
      Dimension Sv2(3,3)
      Dimension Sv3(3,3)
C!    ! eq. 17_2
      S_vis = ZERO
      do i = 1,3
        call voigt_1_2(Avi,Av(1:6,i))
        Call tensor_dot(CAvi,C,Avi,3,3)
        S_vis = S_vis+ vmu(i)*(detF**(-TWOTHIRD)*Avi
     1            -THIRD*detF**(-TWOTHIRD)*CAvi*Cinv)
      end do
      return
      END SUBROUTINE Get_S_vis
C!  Get S_coup =========================================================
      SUBROUTINE Get_S_coup(S_coup, Cinv, E_field, detF, EP, REP,
     1 ZERO, HALF)
      INCLUDE 'ABA_PARAM.INC'
      Dimension S_coup(3,3)
      Dimension Cinv(3,3)
      Dimension E_field(3,1)
      ! Local Variables
      Dimension EtpE(3,3)
      Dimension CiE(3,1)
      Dimension CiEtpCiE(3,3)
      S_coup = ZERO		   
C!    ! eq. 17_3
      Call vector_dyad(EtpE, E_field, 3, E_field, 3)
      Call tensor_dot(CiEtpE, Cinv, EtpE, 3, 3)
      CiE = Matmul(Cinv,E_field)
      Call vector_dyad(CiEtpCiE, CiE, 3, CiE, 3)
      S_coup = EP*REP*detF*(-HALF*CiEtpE*Cinv + CiEtpCiE)
      return
      END SUBROUTINE Get_S_coup
C!  Get S_aniso ========================================================
      SUBROUTINE Get_S_aniso(S_aniso, fibre, C, ak1, ak2, ZERO, ONE,TWO)
      INCLUDE 'ABA_PARAM.INC'
      Dimension S_aniso(3,3)
      Dimension fibre(3,2)
      Dimension C(3,3)
      ! Local variables
      Dimension fdf(3,3)
      S_aniso = ZERO
      do i = 1,1
        Call vector_dyad(fdf, fibre(1,i), 3, fibre(1,i), 3)
        Call tensor_dot(fcf, C, fdf, 3, 3)
        if (fcf .ge. 1) then
          S_aniso = S_aniso + TWO*ak1*(fcf-ONE)*exp(ak2*(fcf-ONE)**TWO)*
     1              fdf
        end if
      end do
      return
      END SUBROUTINE Get_S_aniso
C!   Get Fbar ==========================================================
      SUBROUTINE Get_Fbar(Fbar, F, barJ, detF, THIRD)
      INCLUDE 'ABA_PARAM.INC'
      Dimension Fbar(3,3)
      Dimension F(3,3)
      Fbar   = (barJ/detF)**(THIRD)*F
      return
      END SUBROUTINE Get_Fbar
C!  Get Nominal stress =================================================
      SUBROUTINE Get_SN(SN, S, F)
      INCLUDE 'ABA_PARAM.INC'
      Dimension SN(3,3)
      Dimension S(3,3)
      Dimension F(3,3)
      SN = Matmul(S,Transpose(F))
      return
      END SUBROUTINE Get_SN
C!  Get Nominal stress =================================================
      SUBROUTINE save_S(SVARS, SN)
      INCLUDE 'ABA_PARAM.INC'
      Dimension SVARS(6)
      Dimension SN(3,3)
      call voigt_2_1(SVARS,SN)
      return
      END SUBROUTINE save_S
C!  Get E_Disp==========================================================
      SUBROUTINE Get_E_Disp(E_Disp, Cinv, E_field, detF, EP, REP, ZERO)
      INCLUDE 'ABA_PARAM.INC'
      Dimension E_Disp(3,1)
      Dimension Cinv(3,3)
      Dimension E_field(3,1)
      !Local Variables
      Dimension CiE(3,1)
      E_Disp = ZERO
      CiE   = Matmul(Cinv,E_field)
      E_Disp = detF*EP*REP*CiE   ! Electric Displacement
      return
      END SUBROUTINE Get_E_Disp
C!  Get tensors ========================================================
      SUBROUTINE Get_tensors(CitpCi, CistpCi,
     1 UtpCi, CitpU, UtpU,
     2 SvtpCi, CitpSv, EtpE,
     3 SctpCi, CitpSc, dCinv, dCiEdC, dCiEtpCiEdC, 
     4 CitpEd, dCiEtpCiEdE, EdtpCi, CiEtpE, UnitMat, 
     5 C, Cinv, S_vis, S_coup, E_field, E_disp, detF,
     6 U1bar, se_hyp_I1b, se_hyp_I1bI1b,  c1, c2, c3, ZERO, 
     7 TWO, THREE, SIX, HALF, TWOTHIRD)
      INCLUDE 'ABA_PARAM.INC'
      Dimension CitpCi(3,3,3,3)             
      Dimension CistpCi(3,3,3,3)        
      Dimension UtpCi(3,3,3,3)          
      Dimension CitpU(3,3,3,3)          
      Dimension UtpU(3,3,3,3)           
      Dimension SvtpCi(3,3,3,3)         
      Dimension CitpSv(3,3,3,3)         
      Dimension EtpE(3,3)                
      Dimension SctpCi(3,3,3,3)         
      Dimension CitpSc(3,3,3,3)         
      Dimension dCinv(3,3,3,3)          
      Dimension dCiEdC(3,3,3)           
      Dimension dCiEtpCiEdC(3,3,3,3)    
      Dimension CitpEd(3,3,3)           
      Dimension dCiEtpCiEdE(3,3,3)      
      Dimension EdtpCi(3,3,3)           
      Dimension UnitMat(3,3)                
      Dimension C(3,3)
      Dimension Cinv(3,3)
      Dimension S_vis(3,3)
      Dimension S_coup(3,3)
      Dimension E_field(3,1)
      Dimension E_Disp(3,1)
      !Local variables              
      Dimension CiE(3,1) 
      Call dyad_2_2(CitpCi, Cinv, 3, 3, Cinv,  3, 3)
      Call tensor_stp(CistpCi, Cinv, Cinv)
      Call dyad_2_2(UtpCi, UnitMat, 3, 3, Cinv, 3, 3)
      Call dyad_2_2(CitpU, Cinv, 3, 3, UnitMat, 3, 3)
      Call dyad_2_2(UtpU, UnitMat, 3, 3, UnitMat, 3, 3)
      Call dyad_2_2(SvtpCi, S_vis, 3, 3, Cinv, 3, 3)
      Call dyad_2_2(CitpSv, Cinv, 3, 3, S_vis, 3, 3)
      Call vector_dyad(EtpE, E_field, 3, E_field, 3)
      Call tensor_dot(U1bar, C, UnitMat, 3, 3)
      U1bar         = detF**(-TWOTHIRD)*U1bar
      CiE           = Matmul(Cinv,E_field)
      Call dyad_2_2(SctpCi, S_coup, 3, 3, Cinv, 3, 3)
      Call dyad_2_2(CitpSc, Cinv, 3, 3, S_coup, 3, 3)
      Call SymMatinv_diff(dCinv, Cinv)
      se_hyp_I1b    = c1 + TWO*c2*(U1bar-THREE)
     1                + THREE*c3*(U1bar-THREE)**TWO
      se_hyp_I1bI1b = TWO*c2 + SIX*c3*(U1bar-THREE)
      Call tensor_dot(CiEtpE, Cinv, EtpE, 3, 3)
      Call dyad_2_1(CitpEd, Cinv, 3, 3, E_disp, 3)
      Call dyad_1_2(EdtpCi, E_disp, 3, Cinv, 3, 3)
      do i = 1,3
        do j = 1,3
          do k = 1,3     
            dCiEtpCiEdE(i,j,k) = CiE(i,1)*Cinv(j,k) + CiE(j,1)*Cinv(i,k)
            dCiEdC(i,j,k) = -HALF*(Cinv(i,j)*CiE(k,1)+
     1                             Cinv(i,k)*CiE(j,1))
            do l = 1,3
              dCiEtpCiEdC(i,j,k,l)=-HALF*(Cinv(i,k)*CiE(l,1)*CiE(j,1)+
     1                                    Cinv(i,l)*CiE(k,1)*CiE(j,1)+
     2                                    Cinv(j,k)*CiE(l,1)*CiE(i,1)+
     3                                    Cinv(j,l)*CiE(k,1)*CiE(i,1))
            end do
          end do
        end do
      end do
      return
      END SUBROUTINE Get_tensors
C!  Get C_uu ===========================================================
      SUBROUTINE Get_C_uu(C_uu, C, SvtpCi, CitpSv, Av,
     1 CitpCi, CistpCi, SctpCi, CitpSc, dCiEtpCiEdC, 
     2 UtpCi, CitpU, UtpU, CiEtpE, vmu, tau,
     3 detF, U1bar, se_hyp_I1b, se_hyp_I1bI1b, Bulk_mod, EP, REP, 
     4  DTIME, ZERO, ONE, TWO, FOUR, THIRD, HALF, TWOTHIRD)
      INCLUDE 'ABA_PARAM.INC'
      Dimension C_uu(3,3,3,3)
      Dimension C(3,3)
      Dimension SvtpCi(3,3,3,3)
      Dimension CitpSv(3,3,3,3)
      Dimension Av(6,3)
      Dimension CitpCi(3,3,3,3)
      Dimension CistpCi(3,3,3,3)
      Dimension SctpCi(3,3,3,3)
      Dimension CitpSc(3,3,3,3)
      Dimension dCiEtpCiEdC(3,3,3,3)
      Dimension UtpCi(3,3,3,3)
      Dimension CitpU(3,3,3,3)
      Dimension UtpU(3,3,3,3)
      Dimension vmu(3)
      Dimension tau(3)
      ! Local variables
      Dimension Avi(3,3)
      Dimension C_uu_vol(3,3,3,3)
      Dimension C_uu_hyp(3,3,3,3)
      Dimension C_uu_vis(3,3,3,3)
      Dimension C_uu_coup(3,3,3,3)
      C_uu_vol  = ZERO
      C_uu_hyp  = ZERO
      C_uu_vis  = ZERO
      C_uu_coup = ZERO
C!    ! eq. 22_1 ! C_uu_hyp
      C_uu_vol = Bulk_mod*detF**TWO*CitpCi-
     1           Bulk_mod*(detF**TWO - ONE)*CistpCi
      C_uu_hyp = -(FOUR*THIRD)*(se_hyp_I1b + U1bar*se_hyp_I1bI1b)*
     3           (detF**(-TWOTHIRD)*(UtpCi+CitpU)-
     4           THIRD*U1bar*CitpCi) + FOUR*THIRD*U1bar*
     5           se_hyp_I1b*CistpCi + FOUR*detF**(-FOUR*THIRD)*
     6           se_hyp_I1bI1b*UtpU
C!     !For Neo hookean model
!      C_uu_hyp = FOUR*THIRD*c1*(-detF**(-TWOTHIRD)*(UtpCi+CitpU)
!     1  +U1bar*(THIRD*CitpCi+CistpCi))+Bulk_mod*
!     2  (detF*(detF-HALF)*CitpCi-detF*(detF-ONE)*CistpCi)
C!    ! eq. 22_2 ! C_uu_vis
      C_uu_vis = -TWOTHIRD*(SvtpCi + CitpSv)
      do i = 1, 3
        call voigt_1_2(Avi,Av(1:6,i))
        Call tensor_dot(CdAvi,C,Avi,3,3)
        CdAvi = (detF**(-TWOTHIRD))*CdAvi
        C_uu_vis = C_uu_vis + vmu(i)*(TWOTHIRD*CdAvi -
     1             TWO*(DTIME/tau(i))/(ONE+DTIME/tau(i)))*
     2             (CistpCi-THIRD*CitpCi)
      end do
C!    ! eq. 22_3 ! C_uu_coup
      C_uu_coup = SctpCi + CitpSc + TWO*detF*EP*REP*
     1            dCiEtpCiEdC+detF*EP*REP*CiEtpE*
     2            (CistpCi + HALF*CitpCi)
      write(*,*)"C_uu_vol",C_uu_vol(1,1,1,1)
      write(*,*)"C_uu_hyp",C_uu_hyp(1,1,1,1)
      C_uu     =  C_uu_hyp + C_uu_vol + C_uu_vis + C_uu_coup
      return
      END SUBROUTINE Get_C_uu
C!  Get C_uu_aniso======================================================
      SUBROUTINE Get_C_uu_aniso(C_uu_aniso, fibre, C, ak1, ak2, ZERO,
     1 ONE, TWO, FOUR)
      INCLUDE 'ABA_PARAM.INC'
      Dimension C_uu_aniso(3,3,3,3)
      Dimension fibre(3,2)
      Dimension C(3,3)
      ! Local variables
      Dimension fdf(3,3)
      Dimension fdfdfdf(3,3,3,3)
      C_uu_aniso = ZERO
      do i = 1,1
        Call vector_dyad(fdf, fibre(1,i), 3, fibre(1,i), 3)
        Call tensor_dot(fcf, C, fdf, 3, 3)
        Call dyad_2_2(fdfdfdf,fdf, 3, 3, fdf, 3, 3)
        if(fcf .ge. 1) then
          C_uu_aniso = C_uu_aniso + FOUR*ak1*(ONE+TWO*ak2*(fcf-1))*
     1    exp(ak2*(fcf-ONE)**TWO)*fdfdfdf
        end if
      end do 
      return
      END SUBROUTINE Get_C_uu_aniso
C!  Get C_uphi==========================================================
      SUBROUTINE Get_C_uphi(C_uphi, CitpEd, dCiEtpCiEdE,
     1 detF, EP, REP)
      INCLUDE 'ABA_PARAM.INC'
      Dimension C_uphi(3,3,3)         ! Material tangent modulus relating Stress with electric field
      Dimension CitpEd(3,3,3)
      Dimension dCiEtpCiEdE(3,3,3)
C!    ! eq. 24_1 ! C_uphi
      C_uphi = -CitpEd + detF*EP*REP*dCiEtpCiEdE
      return
      END SUBROUTINE Get_C_uphi
C!  Get C_phiu==========================================================
      SUBROUTINE Get_C_phiu(C_phiu, dCiEdC, EdtpCi, detF,
     1 EP, REP, TWO)
      INCLUDE 'ABA_PARAM.INC'
      Dimension C_phiu(3,3,3)               ! Material tangent modulus relating Electric displacement with strain
      Dimension dCiEdC(3,3,3)
      Dimension EdtpCi(3,3,3)
C!    ! eq. 24_2 ! C_phiu
      C_phiu   = -EdtpCi - TWO*detF*EP*REP*dCiEdC
      return
      END SUBROUTINE Get_C_phiu
C!  Get C_phiphi =======================================================
      SUBROUTINE Get_C_phiphi(C_phiphi, Cinv, detF, EP, REP)
      INCLUDE 'ABA_PARAM.INC'
      Dimension C_phiphi(3,3)         ! Material tangent modulus relating Electric displacement and electric field
      Dimension Cinv(3,3)             ! inverse of the Right Cauchy Green tensor
C!    ! eq. 25 ! C_phiphi
      C_phiphi = -detF*EP*REP*Cinv
      return
      END SUBROUTINE Get_C_phiphi
C!  Get F_int ==========================================================
      SUBROUTINE Get_F_int(Fi_u, Fi_phi, Bu, S_v, Bphi,
     1 E_Disp, w, dtmIJ, NNODE)
      INCLUDE 'ABA_PARAM.INC'
      Dimension Fi_u(3*NNODE,1)       ! Internal forces
      Dimension Fi_phi(NNODE,1)       ! "
      Dimension Bu(6,3*NNODE)         ! Strain-displacement matrix
      Dimension S_v(6,1)              ! S_bar in voigt notation
      Dimension Bphi(3,NNODE)         ! Strain-displacement matrix equivalent in Electric dispalcement-potential
      Dimension E_Disp(3,1)           ! Electric displacement
      Fi_u   = Fi_u   + w*dtmIJ* Matmul(Transpose(Bu),S_v)
      Fi_phi = Fi_phi - w*dtmIJ*Matmul(Transpose(Bphi),E_Disp)
      return
      END SUBROUTINE Get_F_int
C!  Get TSM_G ==========================================================
      SUBROUTINE Get_TSM_G(TSM_G, dNdX, S_bar, a1bar, a1, 
     1  S_bar_v, Bubar, a2bar, a2, Cbar, detF, barJbyJp2by3,
     2  barJ,  NNODE, ZERO, TWO, FIVE, THIRD, TWOTHIRD)
      INCLUDE 'ABA_PARAM.INC'
      Dimension TSM_G(3*NNODE,3*NNODE)! Geometric stiffness matrix
      Dimension dNdX(NNODE,3)         ! Derivative of shape function w.r.t x
      Dimension S_bar(3,3)            ! Total  Second Piola-Kirchhoff stress tensor
      Dimension a1bar(3*NNODE,1)      ! Temp
      Dimension a1(3*NNODE,1)         ! Temp
      Dimension S_bar_v(6,1)          ! S_bar in Voigt notation
      Dimension Bubar(6,3*NNODE)      ! Modified strain displacement matrix
      Dimension a2bar(3*NNODE,3*NNODE)! Temp
      Dimension a2(3*NNODE,3*NNODE)   ! Temp
      Dimension Cbar(3,3)             ! Modified Cauchy Green tensor
      !Local variables
      Dimension g(3*NNODE,3*NNODE)
      TSM_G = ZERO
      g = ZERO
      do i = 1, NNODE
        do j = 1, NNODE
          temp = ZERO
          do k = 1, 3
            do l = 1, 3
              temp = temp + dNdX(i,k)*S_bar(k,l)*dNdX(j,l)
            end do
          end do
          do m = 1,3
            g(3*(i-1)+m,3*(j-1)+m) = temp
          end do
        end do
      end do
      TSM_G = barJbyJp2by3*g
      TSM_G = TSM_G + TWOTHIRD*Matmul((a1bar/barJ)-(a1/detF),
     1       Matmul(Transpose(S_bar_v),Bubar))+TWOTHIRD*
     2      Matmul(Matmul(Transpose(Bubar),S_bar_v),
     3      (Transpose(a1bar)/barJ - Transpose(a1)/detF))
      Call tensor_dot(SC, S_bar, Cbar, 3, 3)
      TSM_G = TSM_G + THIRD*SC*(a2bar/barJ - a2/detF -
     1      FIVE*THIRD*Matmul(a1bar,Transpose(a1bar))/(barJ**TWO) +
     2      THIRD*Matmul(a1,Transpose(a1))/(detF**TWO) +
     3      TWOTHIRD*Matmul(a1bar,Transpose(a1))/(barJ*detF) +
     4      TWOTHIRD*Matmul(a1,Transpose(a1bar))/(barJ*detF))
      return
      END SUBROUTINE Get_TSM_G
C!  Get K ==============================================================
      SUBROUTINE Get_TSM(TSM_uu, TSM_uphi, TSM_phiu,  TSM_phiphi, C_uu,
     1 C_uphi, C_phiu, C_phiphi, Bubar,
     2 Bphi, TSM_G, w, dtmIJ, NNODE)
      INCLUDE 'ABA_PARAM.INC'
      Dimension TSM_uu(3*NNODE,3*NNODE)     ! Tangent Stiffness matrix related to displacement field
      Dimension TSM_uphi(3*NNODE,NNODE)     ! Tangent Stiffness matrix related to coupling between two fields
      Dimension TSM_phiu(NNODE,3*NNODE)     ! "
      Dimension TSM_phiphi(NNODE,NNODE)     ! Tangent Stiffness matrix related to  electric et field
      Dimension C_uu(3,3,3,3)               ! Material tangent modulus relating stress and strain
      Dimension C_uphi(3,3,3)               ! Material tangent modulus relating Stress with electric field
      Dimension C_phiu(3,3,3)               ! Material tangent modulus relating Electric displacement with strain
      Dimension C_phiphi(3,3)               ! Material tangent modulus relating Electric displacement and electric field
      Dimension Bubar(6,3*NNODE)            ! Modified strain displacement matrix
      Dimension Bphi(3,NNODE)               ! Strain-displacement matrix equivalent in Electric dispalcement-potential
      Dimension TSM_G(3*NNODE,3*NNODE)      ! Geometric Tangent Stiffness matrix
      !Local variables  
      Dimension D_uu(6,6)                   ! Voigt form of C_uu
      Dimension D_uphi(6,3)                 ! Voigt form of C_uphi
      Dimension D_phiu(3,6)                 ! Voigt form of C_phiu
      Call voigt_4_2(D_uu, C_uu)
      Call voigt_3_2_i(D_uphi, C_uphi)
      Call voigt_3_2_ii(D_phiu, C_phiu)
C     ! eq. 56_1 to eq. 56_2
      TSM_uu     = TSM_uu     + w*dtmIJ*
     1           (Matmul(Matmul(Transpose(Bubar),D_uu),Bubar)+TSM_G)
      TSM_uphi   = TSM_uphi   + w*dtmIJ*
     1           Matmul(Matmul(Transpose(Bubar), D_uphi), Bphi)
      TSM_phiu   = TSM_phiu   + w*dtmIJ*
     1           Matmul(Matmul(Transpose(Bphi), D_phiu), Bubar)
      TSM_phiphi = TSM_phiphi + w*dtmIJ*
     1           Matmul(Matmul(Transpose(Bphi), C_phiphi), Bphi)
      return
      END SUBROUTINE Get_TSM
C!  Get F_ext ==========================================================
      SUBROUTINE Get_F_ext(Fe_phi, NDLOAD, MDLOAD, JDLTYP, ADLMAG,
     1 COORDS, NNODE)
      INCLUDE 'ABA_PARAM.INC'
      Dimension Fe_phi(NNODE,1)
      Dimension JDLTYP(MDLOAD,*)
      Dimension ADLMAG(MDLOAD,*)
      Dimension COORDS(3,NNODE)
      !Local variables
      Dimension SF(NNODE)
      Dimension x(3,NNODE)
      Dimension xi(2,NNODE)
      Dimension dxdxi(3,2)
      Dimension dNdxi(9,2)
      Dimension snorm(3)
      Dimension w(NNODE)
      Dimension list(NNODE)
      if (NNODE .eq. 4 )NINTP = 3
      if (NNODE .eq. 10)NINTP = 4
      if (NNODE .eq. 8 )NINTP = 4
      if (NNODE .eq. 20)NINTP = 9
      do kload = 1, NDLOAD
        iface = JDLTYP(kload,1)
        call Get_facenodes_3d(nfacenodes, list, iface, NNODE)
        call intpts_2d(xi, w, nfacenodes, NINTP)
        do ip = 1, NINTP
          call Get_N2(SF, nfacenodes, xi(1,ip))
          ! Global coordinates of the Integration points
          x = 0.D0
          do i = 1,3
            do j = 1,nfacenodes
              x(i,ip) = x(i,ip) + COORDS(i,list(j))*SF(j)
            end do
          end do
          ! Computing Shape functions derivatives
          call Get_dNdxi_2(dNdxi, nfacenodes, xi(1,ip))
          ! Jacobian
          do i = 1,3
            do j = 1,2
              dxdxi(i,j) = 0.D0
              do k = 1,nfacenodes
                dxdxi(i,j) = dxdxi(i,j) + COORDS(i,list(k))*dNdxi(k,j)
              end do
            end do
          end do
C!        !normal vector
          snorm(1) = (dxdxi(2,1)*dxdxi(3,2))-(dxdxi(2,2)*dxdxi(3,1))
          snorm(2) = (dxdxi(1,1)*dxdxi(3,2))-(dxdxi(1,2)*dxdxi(3,1))
          snorm(3) = (dxdxi(1,1)*dxdxi(2,2))-(dxdxi(1,2)*dxdxi(2,1))
          det      = dot_product(snorm,snorm)
          det      = dsqrt(det)
          if (det .EQ. 0.D0) then
            write(*,1001) lmn
1001        format(/' *** Error detected in subroutine UEL *** '/
     1        ' element ',i4,' has zero determinant ')
            stop
          endif
          do k = 1, nfacenodes
             i = list(k)
            Fe_Phi(i,1) = Fe_Phi(i,1) + SF(k)*ADLMAG(kload,1)*w(k)*det
          enddo
        enddo
      enddo
      return
      END SUBROUTINE Get_F_ext
C!  Get facenodes_3d ===================================================
      SUBROUTINE Get_facenodes_3d(nfacenodes, list, iface, NNODE)
      INCLUDE 'ABA_PARAM.INC'
      Dimension list(NNODE)
      ! Subroutine to return list of nodes on an element face
      if (NNODE .eq. 4 )nfacenodes = 3
      if (NNODE .eq. 10)nfacenodes = 6
      if (NNODE .eq. 8 )nfacenodes = 4
      if (NNODE .eq. 20)nfacenodes = 8
      if (NNODE .eq. 4)then
        if (iface .eq. 1)list(1:3) = [1,2,3]
        if (iface .eq. 2)list(1:3) = [1,4,2]
        if (iface .eq. 3)list(1:3) = [2,4,3]
        if (iface .eq. 4)list(1:3) = [3,4,1]
      else if (NNODE .eq. 10)then
        if (iface .eq. 1)list(1:6) = [1,2,3, 5, 6,7]
        if (iface .eq. 2)list(1:6) = [1,4,2, 8, 9,5]
        if (iface .eq. 3)list(1:6) = [2,4,3, 9,10,6]
        if (iface .eq. 4)list(1:6) = [3,4,1,10, 8,7]
      else if (NNODE .eq. 8)then
        if (iface .eq. 1)list(1:4) = [1,2,3,4]
        if (iface .eq. 2)list(1:4) = [5,8,7,6]
        if (iface .eq. 3)list(1:4) = [1,5,6,2]
        if (iface .eq. 4)list(1:4) = [2,6,7,3]
        if (iface .eq. 5)list(1:4) = [3,7,8,4]
        if (iface .eq. 6)list(1:4) = [4,8,5,1]
      else if (nelnodes .eq. 20)then
        if (iface .eq. 1)list(1:8) = [1,2,3,4, 9,10,11,12]
        if (iface .eq. 2)list(1:8) = [5,8,7,6,16,15,14,13]
        if (iface .eq. 3)list(1:8) = [1,5,6,2,17,13,18, 9]
        if (iface .eq. 4)list(1:8) = [2,6,7,3,18,14,19,10]
        if (iface .eq. 5)list(1:8) = [3,7,8,4,19,15, 6,11]
        if (iface .eq. 6)list(1:8) = [4,8,5,1,20,16,17,12]
      endif
      return
      END SUBROUTINE Get_facenodes_3d
C!  Intpts_2D===========================================================
      subroutine intpts_2d(xi, w, NNODE, NINTP)
      INCLUDE 'ABA_PARAM.INC'
      Dimension xi(2,*)             ! xi(i,a) ith coord of ath integration point
      Dimension w(*)                ! Integration weight
      if (NNODE>9) then
        write(6, 99001)NNODE
        stop
      end if
      if (NINTP>9) then
        write(6, 99002)NINTP
        stop
      end if
      if ( NINTP.EQ.1 ) then
        if ( NNODE.EQ.4 .or. NNODE.EQ.9 ) then    !     ---   4 or 9 noded quad
          xi(1, 1) = 0.D0
          xi(2, 1) = 0.D0
          w(1)     = 4.D0
        else if ( NNODE.EQ.3 .or. NNODE.EQ.6 ) then !     ---   3 or 6 noded triangle
          xi(1, 1) = 1.D0/3.D0
          xi(2, 1) = 1.D0/3.D0
          w(1)     = 1.D0/2.D0
        end if
      else if ( NINTP.EQ.3 ) then
        xi(1, 1) = 0.5D0
        xi(2, 1) = 0.5D0
        w(1)     = 1.D0/6.D0
        xi(1, 2) = 0.D0
        xi(2, 2) = 0.5D0
        w(2)     = w(1)
        xi(1, 3) = 0.5D0
        xi(2, 3) = 0.D0
        w(3)     = w(1)
      else if ( NINTP.EQ.4 ) then
        if ( NNODE.EQ.4 .or. NNODE.EQ.8 .or. NNODE.EQ.9 ) then
        !     2X2 GAUSS INTEGRATION POINTS FOR QUADRILATERAL
        !     43
        !     12
          cn = 0.5773502691896260D0
          xi(1, 1) = -cn
          xi(1, 2) =  cn
          xi(1, 3) =  cn
          xi(1, 4) = -cn
          xi(2, 1) = -cn
          xi(2, 2) = -cn
          xi(2, 3) =  cn
          xi(2, 4) =  cn
          w(1) = 1.D0
          w(2) = 1.D0
          w(3) = 1.D0
          w(4) = 1.D0
        else if ( NNODE.EQ.3 .or. NNODE.EQ.6 ) then
        !     xi integration points for triangle
          xi(1, 1) = 1.D0/3.D0
          xi(2, 1) = xi(1, 1)
          w(1)     = -27.D0/96.D0
          xi(1, 2) = 0.6D0
          xi(2, 2) = 0.2D0
          w(2)     = 25.D0/96.D0
          xi(1, 3) = 0.2D0
          xi(2, 3) = 0.6D0
          w(3)     = w(2)
          xi(1, 4) = 0.2D0
          xi(2, 4) = 0.2D0
          w(4)     = w(2)
        end if
      else if ( NINTP.EQ.7 ) then
      ! Quintic integration for triangle
        xi(1,1) = 1.d0/3.d0
        xi(2,1) = xi(1,1)
        w(1)    = 0.1125d0
        xi(1,2) = 0.0597158717d0
        xi(2,2) = 0.4701420641d0
        w(2)    = 0.0661970763d0
        xi(1,3) = xi(2,2)
        xi(2,3) = xi(1,2)
        w(3)    = w(2)
        xi(1,4) = xi(2,2)
        xi(2,4) = xi(2,2)
        w(4)    = w(2)
        xi(1,5) = 0.7974269853d0
        xi(2,5) = 0.1012865073d0
        w(5)    = 0.0629695902d0
        xi(1,6) = xi(2,5)
        xi(2,6) = xi(1,5)
        w(6)    = w(5)
        xi(1,7) = xi(2,5)
        xi(2,7) = xi(2,5)
        w(7)    = w(5)
      else if ( NINTP.EQ.9 ) then
        !     3X3 GAUSS INTEGRATION POINTS IN PSI-ETA COORDINATES
        !     789
        !     456
        !     123
        cn = 0.7745966692414830D0
        xi(1, 1) = -cn
        xi(1, 2) =  0.D0
        xi(1, 3) =  cn
        xi(1, 4) = -cn
        xi(1, 5) =  0.D0
        xi(1, 6) =  cn
        xi(1, 7) = -cn
        xi(1, 8) =  0.D0
        xi(1, 9) =  cn
        xi(2, 1) = -cn
        xi(2, 2) = -cn
        xi(2, 3) = -cn
        xi(2, 4) =  0.D0
        xi(2, 5) =  0.D0
        xi(2, 6) =  0.D0
        xi(2, 7) =  cn
        xi(2, 8) =  cn
        xi(2, 9) =  cn
        w1   = 0.5555555555555560D0
        w2   = 0.8888888888888890D0
        w11  = w1*w1
        w12  = w1*w2
        w22  = w2*w2
        w(1) = w11
        w(2) = w12
        w(3) = w11
        w(4) = w12
        w(5) = w22
        w(6) = w12
        w(7) = w11
        w(8) = w12
        w(9) = w11
      end if
99001   format ( // ' *** ERROR ***'/
     &  '  Number of nodes on 2d element is greater ',
     &  'than 9 '/'  No. nodes = ', I5)
99002   format ( // ' *** ERROR ***'/,
     &           '  Number of int. pts on element is greater ',
     &           'than 9 '/'  No. int pts. = ', I5)
      End Subroutine intpts_2d
C!  SHAPE functions 2D =================================================
      SUBROUTINe Get_N2(SF, NNODE, xi)
      INCLUDE 'ABA_PARAM.INC'
C!    ! Calculates shape functions for various element types
      Dimension SF(9)
      Dimension xi(2)
      if (NNODE .eq. 3)then
C!      ! SHAPE FUNCTIONS FOR 3 NODED TRIANGLE
        z = 1.D0 - xi(1) - xi(2)
        SF(1) = xi(1)
        SF(2) = xi(2)
        SF(3) = z
      else if(NNODE .eq. 4)then
C!      ! SHAPE FUNCTIONS FOR 4 NODED QUADRILATERAL
        !  4 3
        !  1 2
        g1 = 0.5D0*(1.D0 - xi(1))
        g2 = 0.5D0*(1.D0 + xi(1))
        h1 = 0.5D0*(1.D0 - xi(2))
        h2 = 0.5D0*(1.D0 + xi(2))
        SF(1) = g1*h1
        SF(2) = g2*h1
        SF(3) = g2*h2
        SF(4) = g1*h2
      else if(NNODE .eq. 6)then
C!      ! SHAPE FUNCTIONS FOR 6 NODED TRIANGLE
        !      3
        !   6     5
        ! 1    4    2
        z = 1.D0 - xi(1) - xi(2)
        SF(1) = (2.D0*xi(1) - 1.D0)*xi(1)
        SF(2) = (2.D0*xi(2) - 1.D0)*xi(2)
        SF(3) = (2.D0*z - 1.D0)*z
        SF(4) = 4.D0*xi(1)*xi(2)
        SF(5) = 4.D0*xi(2)*z
        SF(6) = 4.D0*xi(1)*z
      else if(NNODE .eq. 9)then
C!      ! SHAPE FUNCTIONS FOR 9 NODED LAGRANGIAN ELEMENT
        !  789
        !  456
        !  123
        g1 = -.5D0*xi(1)*(1.D0 - xi(1))
        g2 = (1.D0 - xi(1))*(1.D0 + xi(1))
        g3 = .5D0*xi(1)*(1.D0 + xi(1))
        h1 = -.5D0*xi(2)*(1.D0 - xi(2))
        h2 = (1.D0 - xi(2))*(1.D0 + xi(2))
        h3 = .5D0*xi(2)*(1.D0 + xi(2))
        SF(1) = g1*h1
        SF(2) = g2*h1
        SF(3) = g3*h1
        SF(4) = g1*h2
        SF(5) = g2*h2
        SF(6) = g3*h2
        SF(7) = g1*h3
        SF(8) = g2*h3
        SF(9) = g3*h3
      end if
      return
      END SUBROUTINE Get_N2
C!  DSHAPE 2D ==========================================================
      SUBROUTINE Get_dNdxi_2(dNdxi, NNODE, xi)
      INCLUDE 'ABA_PARAM.INC'
      Dimension dNdxi(9,2)
      Dimension xi(2)
      if (NNODE .eq. 3)then
C!      ! SHAPE FUNCTIONS FOR 3 NODED TRIANGLE
        dNdxi(1, 1) =  1.D0
        dNdxi(1, 2) =  0.D0
        dNdxi(2, 1) =  0.D0
        dNdxi(2, 2) =  1.D0
        dNdxi(3, 1) = -1.D0
        dNdxi(3, 2) = -1.D0
      else if (NNODE .eq. 4) then
C!      ! SHAPE FUNCTIONS FOR 4 NODED QUADRILATERAL
        !  4 3
        !  1 2
        g1  = 0.5D0*(1.D0 - xi(1))
        g2  = 0.5D0*(1.D0 + xi(1))
        h1  = 0.5D0*(1.D0 - xi(2))
        h2  = 0.5D0*(1.D0 + xi(2))
        dg1 = -0.5D0
        dg2 =  0.5D0
        dh1 = -0.5D0
        dh2 =  0.5D0
        dNdxi(1, 1) = dg1*h1
        dNdxi(2, 1) = dg2*h1
        dNdxi(3, 1) = dg2*h2
        dNdxi(4, 1) = dg1*h2
        dNdxi(1, 2) = g1*dh1
        dNdxi(2, 2) = g2*dh1
        dNdxi(3, 2) = g2*dh2
        dNdxi(4, 2) = g1*dh2
      else if(NNODE .eq. 6 .or. NNODE .eq. 3)then
        ! SHAPE FUNCTIONS FOR (3)6 NODED TRIANGLE
        !      3
        !   6     5
        ! 1    4    2
        z = 1.D0 - xi(1) - xi(2)
        dzdp = -1.D0
        dzdq = -1.D0
        dNdxi(1, 1) = 4.D0*xi(1) - 1.D0
        dNdxi(2, 1) = 0.D0
        dNdxi(3, 1) = 4.D0*z*dzdp - dzdp
        dNdxi(4, 1) = 4.D0*xi(2)
        dNdxi(5, 1) = 4.D0*xi(2)*dzdp
        dNdxi(6, 1) = 4.D0*z + 4.D0*xi(1)*dzdp
        dNdxi(1, 2) = 0.D0
        dNdxi(2, 2) = 4.D0*xi(2) - 1.D0
        dNdxi(3, 2) = 4.D0*z*dzdq - dzdq
        dNdxi(4, 2) = 4.D0*xi(1)
        dNdxi(5, 2) = 4.D0*z + 4.D0*xi(2)*dzdq
        dNdxi(6, 2) = 4.D0*xi(1)*dzdq
      else if ( NNODE .eq. 9 ) then
        ! LAG-2 SHAPE FUNCTIONS
        !  7 8 9
        !  4 5 6
        !  1 2 3
        g1 = -.5D0*xi(1)*(1.D0 - xi(1))
        g2 = (1.D0 - xi(1))*(1.D0 + xi(1))
        g3 = .5D0*xi(1)*(1.D0 + xi(1))
        h1 = -.5D0*xi(2)*(1.D0 - xi(2))
        h2 = (1.D0 - xi(2))*(1.D0 + xi(2))
        h3 = .5D0*xi(2)*(1.D0 + xi(2))
        dg1 = -.5D0 + xi(1)
        dg2 = -2.D0*xi(1)
        dg3 =  .5D0 + xi(1)
        dh1 = -.5D0 + xi(2)
        dh2 = -2.D0*xi(2)
        dh3 =  .5D0 + xi(2)
        dNdxi(1, 1) = dg1*h1
        dNdxi(2, 1) = dg2*h1
        dNdxi(3, 1) = dg3*h1
        dNdxi(4, 1) = dg1*h2
        dNdxi(5, 1) = dg2*h2
        dNdxi(6, 1) = dg3*h2
        dNdxi(7, 1) = dg1*h3
        dNdxi(8, 1) = dg2*h3
        dNdxi(9, 1) = dg3*h3
        dNdxi(1, 2) = g1*dh1
        dNdxi(2, 2) = g2*dh1
        dNdxi(3, 2) = g3*dh1
        dNdxi(4, 2) = g1*dh2
        dNdxi(5, 2) = g2*dh2
        dNdxi(6, 2) = g3*dh2
        dNdxi(7, 2) = g1*dh3
        dNdxi(8, 2) = g2*dh3
        dNdxi(9, 2) = g3*dh3
      end if
      return
      END SUBROUTINE Get_dNdxi_2
C!  matrix_identity ====================================================
      SUBROUTINE matrix_identity(A, n)
      INCLUDE 'ABA_PARAM.INC'
      Dimension A(n,n)
      A  = 0.d0
      do i = 1, n
        A(i,i) = 1.d0
      end do
      return
      END SUBROUTINE matrix_identity
C!  m3det ==============================================================
      SUBROUTINE m3det(det, A)
C     ! This subroutine calculates the determinant of a 3x3 matrix [A]
      INCLUDE 'ABA_PARAM.INC'
      Dimension  A(3,3)
      det = A(1,1)*(A(2,2)*A(3,3)-A(3,2)*A(2,3))-
     1      A(1,2)*(A(2,1)*A(3,3)-A(2,3)*A(3,1))+
     2      A(1,3)*(A(2,1)*A(3,2)-A(3,1)*A(2,2))
      return
      END SUBROUTINE m3det
C!  voigt_2_1 ==========================================================
      SUBROUTINE voigt_2_1(B, A)
C     ! Converts 2nd order tensor into 1st order tensor
      INCLUDE 'ABA_PARAM.INC'
      Dimension B(6)
      Dimension A(3,3)
      B = 0.d0
      B(1) = A(1,1)
      B(2) = A(2,2)
      B(3) = A(3,3)
      B(4) = A(1,2)
      B(5) = A(1,3)
      B(6) = A(2,3)
      return
      END SUBROUTINE voigt_2_1
C!  voigt_1_2 ==========================================================
      SUBROUTINE voigt_1_2(B, A)
C     ! This subroutine converts voigt notation of 1st order tensor
C     !into 2nd order tensor
      INCLUDE 'ABA_PARAM.INC'
      Dimension B(3,3)
      Dimension A(6)
      B = 0.d0
      B(1,1) = A(1)
      B(2,2) = A(2)
      B(3,3) = A(3)
      B(1,2) = A(4)
      B(1,3) = A(5)
      B(2,3) = A(6)
      B(2,1) = B(1,2)
      B(3,1) = B(1,3)
      B(3,2) = B(2,3)
      return
      END SUBROUTINE voigt_1_2
C!  voigt_3_2 ==========================================================
      SUBROUTINE voigt_3_2_i(B, A)
C     ! converts 3rd order tensor into 2nd order tensor(3x3x3 into 6x3)
      INCLUDE 'ABA_PARAM.INC'
      Dimension B(6,3)
      Dimension A(3,3,3)
      B = 0.d0
      do i = 1,3
        B(1,i) = A(1,1,i)
        B(2,i) = A(2,2,i)
        B(3,i) = A(3,3,i)
        B(4,i) = A(1,2,i)
        B(5,i) = A(1,3,i)
        B(6,i) = A(2,3,i)
      end do
      return
      END SUBROUTINE voigt_3_2_i
C!  voigt_3_2 ==========================================================
      SUBROUTINE voigt_3_2_ii(B, A)
C     ! converts 3rd order tensor into 2nd order tensor(3x3x3 into 6x3)
      INCLUDE 'ABA_PARAM.INC'
      Dimension B(3,6)
      Dimension A(3,3,3)
      B = 0.d0
      do i = 1,3
        B(i,1) = A(i,1,1)
        B(i,2) = A(i,2,2)
        B(i,3) = A(i,3,3)
        B(i,4) = A(i,1,2)
        B(i,5) = A(i,1,3)
        B(i,6) = A(i,2,3)
      end do
      return
      END SUBROUTINE voigt_3_2_ii
C!  voigt_4_2 ==========================================================
      SUBROUTINE voigt_4_2(B, A)
C     ! Converts 4th order tensor into second order tensor
      INCLUDE 'ABA_PARAM.INC'
      Dimension B(6,6)
      Dimension A(3,3,3,3)
      B = 0.d0
      do i = 1,3
        do j = 1,3
          B(i,j) = A(i,i,j,j)
        end do
      end do
      do i = 1,3
        B(i,4) = A(i,i,1,2)
        B(i,5) = A(i,i,1,3)
        B(i,6) = A(i,i,2,3)
        B(4,i) = A(1,2,i,i)
        B(5,i) = A(1,3,i,i)
        B(6,i) = A(2,3,i,i)
      end do
      B(4,4)   = A(1,2,1,2)
      B(4,5)   = A(1,2,1,3)
      B(4,6)   = A(1,2,2,3)
      B(5,4)   = A(1,3,1,2)
      B(5,5)   = A(1,3,1,3)
      B(5,6)   = A(1,3,2,3)
      B(6,4)   = A(2,3,1,2)
      B(6,5)   = A(2,3,1,3)
      B(6,6)   = A(2,3,2,3)
      return
      END SUBROUTINE voigt_4_2
C!  tensor_dot =========================================================
      SUBROUTINE tensor_dot(c, A, B, m, n)
C     ! This subroutine returns the tensor dot product
      INCLUDE 'ABA_PARAM.INC'
      Dimension B(m,n)
      Dimension A(m,n)
      c = 0.d0
      do i = 1,m
        do j = 1, n
          c = c + A(i,j)*B(i,j)
        end do
      end do
      return
      END SUBROUTINE tensor_dot
C!  tensor_stp =========================================================
      SUBROUTINE tensor_stp(C, A, B)
C     ! THIS SUBROUTINE CALCULATES SPECIAL TENSOR PRODUCT
      INCLUDE 'ABA_PARAM.INC'
      Dimension C(3,3,3,3)
      Dimension A(3,3)
      Dimension B(3,3)
      C = 0.d0
      do i = 1,3
        do j = 1,3
          do k = 1,3
            do l = 1,3
              C(i,j,k,l) = (A(i,k)*B(j,l) + A(i,l)*B(j,k))/2.0d0
            end do
          end do
        end do
      end do
      return
      END SUBROUTINE tensor_stp
C!  vector_dyad ========================================================
      SUBROUTINE vector_dyad(C, A, n, B, m)
C     ! Computes dyadic product of two vectors A(n),B(m)
      INCLUDE 'ABA_PARAM.INC'
      Dimension A(n)
      Dimension B(m)
      Dimension C(n,m)
      C = 0.d0
      do i = 1, n
        do j = 1,m
          C(i,j) = A(i)*B(j)
        end do
      end do
      return
      END SUBROUTINE vector_dyad
C!  dyad_2_2 ===========================================================
      SUBROUTINE dyad_2_2(C, A, m, n, B, p, q)
C     ! This subroutine calculates dyadic product of A of order mxn and
C     ! B of order pxq and stores it in C(m,n,p,q)
      INCLUDE 'ABA_PARAM.INC'
      Integer :: p,q
      Dimension C(m,n,p,q)
      Dimension A(m,n)
      Dimension B(p,q)
      C = 0.d0
      do i = 1,m
        do j = 1,n
          do k = 1,p
            do l = 1,q
              C(i,j,k,l) = A(i,j)*B(k,l)
            end do
          end do
        end do
      end do
      return
      END SUBROUTINE dyad_2_2
C!  dyad_3_1 ===========================================================
      SUBROUTINE dyad_3_1(C, A, p, q, r, B, m)
C     ! This subroutine calculates dyadic product of A of order pxqxr and
C     ! B of order m and stores it in C(p,q,rm)
      INCLUDE 'ABA_PARAM.INC'
      Integer :: p,q,r
      Dimension C(p,q,r,m)
      Dimension A(p,q,r)
      Dimension B(m)
      C = 0.d0
      do i = 1,p
        do j = 1,q
          do k = 1,r
            do l = 1,m
              C(i,j,k,l) = A(i,j,k)*B(l)
            end do
          end do
        end do
      end do
      return
      END SUBROUTINE dyad_3_1
C!  dyad_1_3 ===========================================================
      SUBROUTINE dyad_1_3(C, A, m, B, p, q, r)
C     ! This subroutine calculates dyadic product of A of order m and
C     ! B of order p,q,r and stores it in C(m,p,q,r)
      INCLUDE 'ABA_PARAM.INC'
      Integer :: p, q, r
      Dimension C(m,p,q,r)
      Dimension A(m)
      Dimension B(p,q,r)
      C = 0.d0
      do i = 1,m
        do j = 1,p
          do k = 1,q
            do l = 1,r
              C(i,j,k,l) = A(i)*B(j,k,l)
            end do
          end do
        end do
      end do
      return
      END SUBROUTINE dyad_1_3
C!  dyad_1_2 ===========================================================
      SUBROUTINE dyad_1_2(C, A, p, B, m, n)
C     ! This subroutine calculates dyadic product of A of order px1 and
C     ! B of order mxn and stores it in C(p,m,n)
      INCLUDE 'ABA_PARAM.INC'
      Integer p
      Dimension C(p,m,n)
      Dimension A(p)
      Dimension B(m,n)
      C = 0.d0
      do i = 1,p
        do j = 1,m
          do k = 1,n
            C(i,j,k) = A(i)*B(j,k)
          end do
        end do
      end do
      return
      END SUBROUTINE dyad_1_2
C!  dyad_2_1 ===========================================================
      SUBROUTINE dyad_2_1(C, A, p, q, B, m)
C     ! This subroutine calculates dyadic product of A of order pxq and
C     ! B of order mx1 and stores it in C(p,q,m)
      INCLUDE 'ABA_PARAM.INC'
      Integer p,q
      Dimension C(p,q,m)
      Dimension A(p,q)
      Dimension B(m)
      C = 0.d0
      do i = 1,p
        do j = 1,q
          do k = 1,m
            C(i,j,k) = A(i,j)*B(k)
          end do
        end do
      end do
      return
      END SUBROUTINE dyad_2_1
C!  tens4x1 ============================================================
      SUBROUTINE tens4x1(C, A, B)
C     ! This subroutine computes inner product of 4th order tensor
C     ! A(3,3,3,3) with first order tensor B(3) to give C(3,3,3,1)
      INCLUDE 'ABA_PARAM.INC'
      Dimension C(3,3,3)
      Dimension A(3,3,3,3)
      Dimension B(3)
      C = 0.d0
      do i = 1,3
        do j = 1,3
          do k = 1,3
            do m = 1,3
              C(i,j,k) = C(i,j,k) + A(i,j,k,m)*B(m)
            end do
          end do
        end do
      end do
      return
      END SUBROUTINE tens4x1
C!   matinv3D===========================================================
      SUBROUTINE matinv3D(A_inv,A)
      ! Returns inverse of 3x3 matrix
      INCLUDE 'ABA_PARAM.INC'
      Dimension A(3,3)
      Dimension A_inv(3,3)
      A_inv = 0.D0
      det_A = A(1,1)*(A(2,2)*A(3,3) - A(3,2)*A(2,3)) -A(2,1)*(A(1,2)
     1        *A(3,3) - A(3,2)*A(1,3)) + A(3,1)*(A(1,2)*A(2,3)-A(2,2)
     2        *A(1,3))
      if (det_A .le. 0.d0) then
        write(*,*) 'WARNING: subroutine matinv3D:'
        write(*,*) 'WARNING: det of mat=',det_A
        return
      end if
      det_A_inv = 1.d0/det_A
      A_inv(1,1) = det_A_inv * (A(2,2)*A(3,3) - A(3,2)*A(2,3))
      A_inv(1,2) = det_A_inv * (A(3,2)*A(1,3) - A(1,2)*A(3,3))
      A_inv(1,3) = det_A_inv * (A(1,2)*A(2,3) - A(2,2)*A(1,3))
      A_inv(2,1) = det_A_inv * (A(3,1)*A(2,3) - A(2,1)*A(3,3))
      A_inv(2,2) = det_A_inv * (A(1,1)*A(3,3) - A(3,1)*A(1,3))
      A_inv(2,3) = det_A_inv * (A(2,1)*A(1,3) - A(1,1)*A(2,3))
      A_inv(3,1) = det_A_inv * (A(2,1)*A(3,2) - A(3,1)*A(2,2))
      A_inv(3,2) = det_A_inv * (A(3,1)*A(1,2) - A(1,1)*A(3,2))
      A_inv(3,3) = det_A_inv * (A(1,1)*A(2,2) - A(2,1)*A(1,2))
      return
      END SUBROUTINE matinv3D
C!  SymMatinv_diff =====================================================
      SUBROUTINE SymMatinv_diff(B, A)
C     ! This subroutine computes differentiation operator on C^-1 w.r.t. 
C     ! symmetric matrix C
C     ! A=C^-1
C     ! Ref: C S Jog Continuum Mechanics vol. 1 eqn 1.236 and 1.240
      INCLUDE 'ABA_PARAM.INC'
      Dimension B(3,3,3,3)
      Dimension A(3,3)
      B = 0.d0
      do i = 1, 3
        do j = 1, 3
          do k = 1, 3
            do l = 1, 3
              B(i,j,k,l) = -0.5d0*(A(i,k)*A(l,j)+A(i,l)*A(k,j))
            end do
          end do
        end do
      end do
      return
      END SUBROUTINE SymMatinv_diff