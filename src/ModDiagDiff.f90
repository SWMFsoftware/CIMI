!*******************************************************************************
!
!                               ModDiagDiff.f90  
!
! This module contains subroutines that calculates momentum space diffusion
!  in (Q1, Q2) coordinates.
!  where (Q1, Q2) is found such that cross-diffusion coef., DQ1Q2 and DQ2Q1 are
!  zero [Albert and Young, 2005].
!
!  Q1 = K
!  const Q2 curves: dE/da0 = DaE/Daa
!
!  D_Q1Q1 = DKK = Daa(dK/da)^2
!  D_Q2Q2 = (DEE - 2*s*DaE + s^2*Daa)(dQ2/dE)^2
!         = (DEE - DaE^2/Daa)(dQ2/dE)^2 where slope is not limited
! 
! Created by Suk-Bin Kang, NASA/GSFC Geospace Physics Lab, in Jan - Mar 2018.
!
!*******************************************************************************

module ModDiagDiff 
  use ModCimiGrid, only: ir=>np,ip=>nt,iw=>nm,ik=>nk
  use ModUtilities, ONLY: CON_stop
  use CIMI_waves,   ONLY: E_Q2c0,E_Q2h0,cDqq10,cDqq20,hDqq10,hDqq20


  private !! except

  public :: iq            ,&
       !!VarQ          ,& ! variable Q2 [keV]
       !!E_Q2c         ,& ! E [keV] for const. Q2 curve, chorus
       !!E_Q2h         ,& ! E [keV] for const. Q2 curve, hiss
       !!cDqq1,cDqq2   ,& ! diffusion coef. in (Q1,Q2) for chorus
       !!hDqq1,hDqq2   ,& ! diffusion coef. in (Q1,Q2) for chorus
       !!PSD_Q         ,& ! phase space density [#s3/kg3m6] in fixed Q2
       !!PSD_CHTest  ,& !    "   "      " for chorus diffusion test
       !!PSD_HITest  ,& !    "   "      " for chorus diffusion test
       SlopeQ2Max                    ,&
       UsePitchAngleDiffusionTest    ,&
       UseEnergyDiffusionTest        ,&
       ! subroutines
       diffuse_Q2    ,& ! calcualte diffusion in Q2 and fixed Q1
       diffuse_Q1    ,& !     "         "     in Q1 and fixed Q2
       calc_DQQ      ,& ! calculate Dq1q1, Dq2q2 from Daa,DaE,DEE
       calc_Q2_only  ,& ! Does less than calc_DQQ since we read from table
       mapPSDtoQ     ,& ! map PSD from M [J/T] to Q2 [keV]
       mapPSDtoE     ,& ! map PSD from Q2 [keV] to M [J/T]
       interpol_D_coefK      ,&
       init_PSD_for_diff_test,&
       calc_Dcoef_for_diff_test,&
       write_PSD_for_diff_test,&
       init_diag_diff
  
  !private :: cSign,hSign  ! sign of DaE for chorus and hiss
  !           rpp          ! plasma pause location in RE
  !           iLpp         ! MLT index at plasma pause location
  !           icfpefce0,iph     ! closest fpe/fce to table values 
  !                             at given latitude and MLT   
  ! subroutines
  !           find_loc_plasmapause        ,&
  !           tridiagonal                 ,&
  !           find_ompe_index             ,&
  !           calc_Q_curve                ,&
  !           DaEtoDQQ                    ,&
  !           interpol_D_coef             ,&
  !           rk4                         ,&
  !           write_Q2info                ,&
  !           calc_num_ptl                ,&
  !           lintp                       ,&
  !           lintp2                      ,&
  !           locate1                     ,&
  !           spline 
  
  
  ! Variables  
  integer,parameter :: iq=100
  real :: VarQ(0:iq+1)
  real, public :: Eq(0:iq+1)
  real, allocatable, dimension (:,:,:,:):: E_Q2c,E_Q2h,&
                                           cDqq1,cDqq2,hDqq1,hDqq2,&
                                           cSign,hSign
  real, allocatable, dimension(:,:,:,:) :: Dqq1K, Dqq2K, dQ2dEK, E_Q2K,&
                                           PSD_Q, PSDcopy, PSD_Qcopy
  real cLambda2D           ! 1 / analytic solution decay time scale
  real,allocatable :: PSD_CHTest(:),PSD_HITest(:)
  real, allocatable :: rpp(:)
  integer, allocatable :: iLpp(:)
  ! true = hiss, false = chorus
  logical, allocatable :: IsPlasmasphere_C(:,:)

  ! Things that can be set once per fieldpara:
  ! Remapping weights
  integer, allocatable :: kRangeMapQ_IIC(:,:,:,:), iBracketMapQ_IIC(:,:,:,:)
  real, allocatable :: WeightMapQLow_IIC(:,:,:,:), WeightMapQHigh_IIC(:,:,:,:),&
       DeltaMapQ_IIC(:,:,:,:)
  ! Conservative remapping weights
  integer, parameter :: nOverlapMax = iq+iw
  integer, allocatable :: nOverlapMapE_IC(:,:,:), &
       iSourceMapE_IIC(:,:,:,:), iTargetMapE_IIC(:,:,:,:)
  real, allocatable :: OverlapMapE_IIC(:,:,:,:)
  ! diffuse_Q2: Jacobian G_Q2; diffuse_Q1: G_a, dK/da/K and G_Q1
  real, allocatable :: GQ2_IIC(:,:,:,:), Ga_IC(:,:,:), dKdaK_IC(:,:,:), &
       GQ1_IC(:,:,:)
  
  ! Maximum |dE/da0| of constant Q2 curves (0 = no diffusion)
  real :: SlopeQ2Max = 2.0
  
  logical :: UsePitchAngleDiffusionTest=.false.,&
             UseEnergyDiffusionTest=.false.  
  ! Use test_diff.f90 
  !  instead of cimi.f90

contains

  subroutine init_diag_diff
    use ModCimi, ONLY: MinLon, MaxLon

    if( allocated( PSD_Q ) ) RETURN
    allocate( PSD_Q(ir,MinLon:MaxLon,iq,ik), &
         Dqq1K(ir,MinLon:MaxLon,iq,0:ik+1), &
         Dqq2K(ir,MinLon:MaxLon,iq,0:ik+1), &
         dQ2dEK(ir,MinLon:MaxLon,iq,0:ik+1), &
         E_Q2K(ir,MinLon:MaxLon,iq,0:ik+1), &
         iLpp(MinLon:MaxLon), rpp(MinLon:MaxLon), &
         PSDcopy(ir,MinLon:MaxLon,iw,ik), PSD_Qcopy(ir,MinLon:MaxLon,iq,ik), &
         IsPlasmasphere_C(ir,MinLon:MaxLon) )
    IsPlasmasphere_C = .false.
    iLpp = 0

    allocate(kRangeMapQ_IIC(2,ik,ir,MinLon:MaxLon), &
         iBracketMapQ_IIC(iq,ik,ir,MinLon:MaxLon), &
         WeightMapQLow_IIC(iq,ik,ir,MinLon:MaxLon), &
         WeightMapQHigh_IIC(iq,ik,ir,MinLon:MaxLon), &
         DeltaMapQ_IIC(iq,ik,ir,MinLon:MaxLon), &
         nOverlapMapE_IC(ik,ir,MinLon:MaxLon), &
         iSourceMapE_IIC(nOverlapMax,ik,ir,MinLon:MaxLon), &
         iTargetMapE_IIC(nOverlapMax,ik,ir,MinLon:MaxLon), &
         OverlapMapE_IIC(nOverlapMax,ik,ir,MinLon:MaxLon), &
         GQ2_IIC(iq,0:ik+1,ir,MinLon:MaxLon), &
         Ga_IC(0:ik+1,ir,MinLon:MaxLon), &
         dKdaK_IC(0:ik+1,ir,MinLon:MaxLon), GQ1_IC(0:ik+1,ir,MinLon:MaxLon))
    
  end subroutine init_diag_diff

! ************************************************************************
!                        find_loc_plasmapause
!  Routine finds which cells are located in the plasmasphere
! ************************************************************************
  subroutine find_loc_plasmapause
  use ModCimiGrid, only: np,nt, MinLonPar,MaxLonPar,MinLonGlobal
  use ModCimiTrace, only: ro,iba,volume
  use ModPlasmasphere, ONLY:PlasDensity_C,find_plasmasphere_column
  implicit none

  integer i,j,iLonGlobal

  do j=MinLonPar,MaxLonPar
     iLonGlobal = MinLonGlobal + j - 1
     IsPlasmasphere_C(:,j)=.false.
     iLpp(j)=0
     rpp(j)=0.
     call find_plasmasphere_column(iba(j),PlasDensity_C(1:iba(j),iLonGlobal),&
          ro(1:iba(j),j),volume(1:iba(j),j),IsPlasmasphere_C(1:iba(j),j))
     do i=1,iba(j)
        if (IsPlasmasphere_C(i,j)) then
           rpp(j)=ro(i,j)
           iLpp(j)=i
        endif
     enddo
  enddo

  end subroutine find_loc_plasmapause
  
  
! ************************************************************************
!                            diffuse_Q2
!  Routine calculates the change of electron distributions due to
!  diffusion in Q2.
! ************************************************************************
  subroutine diffuse_Q2
  use ModConst, only: cLightSpeed, cElectronCharge
  use ModCimiPlanet, only: ijs=>nspec,&
                           NameSpeciesExtension_I,amu_I
  use ModCimiGrid, only: ir=>np,ip=>nt,ik=>nk
  use ModCimiInitialize, only: xjac
  use ModCimi, only: f2,dt
  use CIMI_waves, only: UseChorus, UseHiss,TypeChorus,TypeHiss,&
                     CHpower,HIpower,&
                     Cpower0,Hpower0,BLc0,BLh0
  use ModCimiTrace, only: iba,bo,ro
  use ModCimi,       ONLY: MinLonPar,MaxLonPar
  !!use diagDiffCoef, only: iq,VarQ,Dqq2K,Dqq2K,dQ2dEK,E_Q2K,PSD_Q,&
  !!                        icfpefce0,ihfpefce0,iLpp
  implicit none

  real,dimension(iq,ik) :: Dqq2,PSD
  real,dimension(iq) :: G_Q2,Dqq2m,Dqq2g
  real,dimension(iq) :: b1,b2,b3,b4,fnew
  real dU_Q2,jac0,E0,E02,ompe1,Po
  integer n,i,j,k,m,nel
  logical DoDiff

! (0) Do not calculate diffusion in Q2 when Q1 diffusion is tested
  if (.not.UsePitchAngleDiffusionTest) then 

!(1) Find the "n" corresponds to electrons, nel 
  nel=0
  do n=1,ijs
     if (NameSpeciesExtension_I(n).eq.'_e') nel=n
  enddo

!(2) Determine dU_Q2
  dU_Q2=log(VarQ(2)/VarQ(1))
  jac0=dt/dU_Q2/dU_Q2
  E0=1.673e-27*amu_I(nel)*cLightSpeed*cLightSpeed &
                       /1000./cElectronCharge
  E02=2.*E0

  do j=MinLonPar,MaxLonPar    ! start of j
     do i=1,iba(j)      ! start of i
        DoDiff=.False.
        if (.not.IsPlasmasphere_C(i,j).and.UseChorus) then
!(3) outside plasmasphere
           select case(TypeChorus)
           case('UCLA')
             Po=(BLc0/bo(i,j))*CHpower(i,j)/Cpower0
           case('BU')
             Po=CHpower(i,j)/Cpower0
           end select
           DoDiff=.True.
        else if (IsPlasmasphere_C(i,j).and.UseHiss) then
!(4) inside plasmasphere
           select case(TypeHiss)
           case('UCLA')
             Po=(BLh0/bo(i,j))*HIpower(i,j)/Hpower0
           case('BU')
             Po=HIpower(i,j)/Hpower0
           end select
           DoDiff=.True.
        else
           !!! Either inside the plasmasphere, but not using hiss,
           !!! or not using chorus and not using hiss
           Po=-1
           DoDiff=.false.
        endif
        ! no mapping if Po =< 0.
        !write(*,*) '!!! Po', Po
        if (Po.le.0.) DoDiff=.False.
        if (DoDiff) then
           Dqq2(1:iq,1:ik)=Dqq2K(i,j,1:iq,1:ik)*Po
           PSD(1:iq,1:ik)=PSD_Q(i,j,1:iq,1:ik)
           do m=1,ik      ! start of m
!(5) calulate Jacobian G_Q2
              G_Q2(:)=GQ2_IIC(:,m,i,j) 
!(6) calculate Dq2q2 at each mid-grid point
              Dqq2g(:)=Dqq2(:,m)*G_Q2(:)
              do k=1,iq-1   ! start of k
                 Dqq2m(k)=0.5*(Dqq2g(k)+Dqq2g(k+1))    ! arithmetic mean
              enddo       ! end of k
!(7) Set BTCS (Backward Time and Cetral Space) variables
              do k=2,iq-1   ! start of k
                 b1(k)=-Dqq2m(k-1)/G_Q2(k)*jac0
                 b3(k)=-Dqq2m(k  )/G_Q2(k)*jac0
                 b2(k)=1.-b1(k)-b3(k)
                 b4(k)=PSD(k,m)
              enddo       ! end of k
!(8) Apply boundary condition
              if (.not.UseEnergyDiffusionTest) then
                 b4(2)=b4(2)-b1(2)*PSD(1,m)         ! const. at lowest V
              else
                 b2(2)=b1(2)+b2(2)                  ! zero gradient
              endif
                 
              b4(iq-1)=b4(iq-1)-b3(iq-1)*PSD(iq,m)  ! const. at highest V
!(9) Compute diffusion using Thomas Algorithm
              call tridiagonal(b1(2:iq-1),b2(2:iq-1),b3(2:iq-1),b4(2:iq-1),iq-2,&
                               fnew(2:iq-1))
              if (UseEnergyDiffusionTest) fnew(1)=fnew(2)
!(10) Make sure f2 > 0
              do k=2,iq-1   ! start of k
                 if (fnew(k).gt.1.e90) then
                    write(*,*) ' PSD > 1.e90 !'
                    write(*,'(a,4i3)') 'i,j,k,m =',i,j,k,m
                    write(*,'(1p3E15.7)') PSD(k-1:k+1,m)
                    write(*,'(1pE15.7)') fnew(k)
                    write(*,'(1p2E15.7)') Dqq2m(k-1:k)/G_Q2(k)
                    call CON_stop('IM: CIMI dies in diffuse_Q2')
                 endif
                 if (fnew(k).ne.fnew(k).or.fnew(k).lt.-1.e-50) then
                    write(*,'(a,i3,a,i3,a,i3,a,i3,a)') &
                    'At i =',i,' j=',j,', k=',k,', m =',m,' in diffusion_Q2'
                    write(*,*) fnew(k)
                    write(*,'(1p10E11.3)') fnew(2:iq-1)
                    write(*,*) ' f2(t-1)'
                    write(*,'(1p10E11.3)') PSD(:,m)
                    write(*,*) ' D_Q2Q2(t)'
                    write(*,'(1p10E11.3)') Dqq2m(1:iq-1)
                    write(*,*) ' G_Q2(t)'
                    write(*,'(1p10E11.3)') G_Q2(:)
                    write(*,*) ' dQ2/dE(t)'
                    write(*,'(1p10E11.3)') dQ2dEK(i,j,1:iq,m)
                    write(*,*) ' E(t) for const. Q2'
                    write(*,'(1p10E11.3)') E_Q2K(i,j,1:iq,m)
                    call CON_stop('IM: CIMI dies in diffuse_Q2')
                 endif
              enddo       ! end of k
!(11) Update PSD_Q
              PSD_Q(i,j,2:iq-1,m)=fnew(2:iq-1)
           enddo          ! end of m
        endif
     enddo             ! end of i
  enddo                ! end of j
  
  endif ! end of (.not.UsePitchAngleDiffusion)
  
  end subroutine diffuse_Q2


! ************************************************************************
!                            diffuse_Q1
!  Routine calculates the change of electron distributions due to
!  diffusion in Q1(=K).
! ************************************************************************
  subroutine diffuse_Q1
  use ModCimiPlanet, only: re_m,&
                           ijs=>nspec,&
                           NameSpeciesExtension_I
  use ModCimiGrid, only: ir=>np,ip=>nt,ik=>nk
  use ModCimiInitialize, only: xjac,xk
  use ModCimi, only: f2,dt
  use CIMI_waves, only: UseChorus, UseHiss,TypeChorus,TypeHiss,&
                     CHpower,HIpower,&
                     Cpower0,Hpower0,BLc0,BLh0
  use ModCimiTrace, only: iba,bo,bm,ro,tya,y=>sinA,ekev,iw2
  use ModCimi,       ONLY: MinLonPar,MaxLonPar
  !!use diagDiffCoef, only: iq,Dqq1K,PSD_Q,&
  !!                        icfpefce0,ihfpefce0,iLpp
  implicit none

  real,dimension(iq,ik) :: PSD
  real,dimension(iq,0:ik+1) :: Daa1
  real,dimension(0:ik+1) :: VarK,G_a,bm1,G_Q1,dKda_K,Dqq1m,Dqq1g
  real,dimension(ik) :: b1,b2,b3,b4,fnew
  real dU_Q1,jac0,Po,cosa,sina
  integer n,i,j,k,m,nel
  logical DoDiff
  logical,dimension(0:ik+1) :: IsValid

! (0) Do not calculate diffusion in Q2 when Q1 diffusion is tested
  if (.not.UseEnergyDiffusionTest) then 

!(1) Find the "n" corresponds to electrons, nel 
  nel=0
  do n=1,ijs
     if (NameSpeciesExtension_I(n).eq.'_e') nel=n
  enddo

  do j=MinLonPar,MaxLonPar ! start of j
     do i=1,iba(j)         ! start of i
!(2) Determine dU_Q1
        !!VarK(0:ik+1)=xk(0:ik+1)/re_m*ro(i,j)  ! K in T^0.5 RE
        VarK(0:ik+1)=xk(0:ik+1)/re_m  ! K in T^0.5 RE
        dU_Q1=log(VarK(2)/VarK(1))
        jac0=dt/dU_Q1/dU_Q1
        DoDiff=.False.
        if (.not.IsPlasmasphere_C(i,j).and.UseChorus) then
!(3) outside plasmasphere
           select case(TypeChorus)
           case('UCLA')
             Po=(BLc0/bo(i,j))*CHpower(i,j)/Cpower0
           case('BU')
             Po=CHpower(i,j)/Cpower0
           end select
           DoDiff=.True.
        else if (IsPlasmasphere_C(i,j).and.UseHiss) then
!(4) inside plasmasphere
           select case(TypeHiss)
           case('UCLA')
             Po=(BLh0/bo(i,j))*HIpower(i,j)/Hpower0
           case('BU')
             Po=HIpower(i,j)/Hpower0
           end select
           DoDiff=.True.
        else 
           !!! Either inside the plasmasphere, but not using hiss, ore
           !!! or not using chorus and not using hiss
           Po=-1.
           DoDiff=.false.
        endif
        ! no mapping if Po =< 0.
        if (Po.le.0.) DoDiff=.False.
        if (DoDiff) then
           Daa1(1:iq,0:ik+1)=Dqq1K(i,j,1:iq,0:ik+1)*Po
           PSD(1:iq,1:ik)=PSD_Q(i,j,1:iq,1:ik)
!(5) Jacobian G_Q1, cached by set_diag_diff_cache
           G_a(:)=Ga_IC(:,i,j)
           dKda_K(:)=dKdaK_IC(:,i,j)
           G_Q1(:)=GQ1_IC(:,i,j)
           do k=1,iq        ! start of k
!(6) calculate Dq1q1 at each mid-grid point
              Dqq1g(0:ik+1)=Daa1(k,0:ik+1)*G_a(0:ik+1)*dKda_K(0:ik+1) &
                   *GQ2_IIC(k,0:ik+1,i,j)
              G_Q1(0:ik+1)=GQ1_IC(0:ik+1,i,j)*GQ2_IIC(k,0:ik+1,i,j)
              do m=0,ik     ! start of m
                 Dqq1m(m)=0.5*(Dqq1g(m)+Dqq1g(m+1))              ! arithmetic mean
              enddo         ! end of m
              ! No flux through cells outside CIMI energy grid
              do m=1,ik
                 IsValid(m)=E_Q2K(i,j,k,m).ge.ekev(i,j,1,m,nel) .and. &
                      E_Q2K(i,j,k,m).lt.ekev(i,j,max(2,iw2(m,nel)),m,nel)
              enddo
              IsValid(0)=IsValid(1)
              IsValid(ik+1)=IsValid(ik)
              do m=0,ik
                 if (.not.(IsValid(m).and.IsValid(m+1))) Dqq1m(m)=0.
              enddo
!(7) Set BTCS (Backward Time and Cetral Space) variables
              do m=1,ik     ! start of k
                 b1(m)=-Dqq1m(m-1)/G_Q1(m)*jac0
                 b3(m)=-Dqq1m(m)/G_Q1(m)*jac0
                 b2(m)=1.-b1(m)-b3(m)
                 b4(m)=PSD(k,m)
              enddo         ! end of m
!(8) Apply boundary condition
              b2(1)=b1(1)+b2(1)                     ! zero gradient at lowest K
              if (.not.UsePitchAngleDiffusionTest) &
                 b2(ik)=b2(ik)+b3(ik)               ! zero gradient at highest K
!(9) Compute diffusion using Thomas Algorithm
              call tridiagonal(b1,b2,b3,b4,ik,fnew)
              !!call tridiagonal(b1(1:ik-1),b2(1:ik-1),b3(1:ik-1),&
              !!                 b4(1:ik-1),ik-1,fnew(1:ik-1))
              !!fnew(ik)=PSD(k,ik)
!(10) Make sure f2 > 0
              do m=1,ik     ! start of m
                 if (fnew(m).ne.fnew(m).or.fnew(m).lt.-1.e-50) then
                    write(*,'(a,i3,a,i3,a,i3,a,i3,a)') &
                    'At i =',i,' j=',j,', k=',k,', m =',m,' in diffusion_Q1'
                    write(*,*) fnew(m)
                    write(*,'(1p10E11.3)') fnew(1:ik)
                    write(*,*) ' f2(t-1) in #s3/m6/kg3'
                    write(*,'(1p10E11.3)') PSD(k,:)
                    write(*,*) ' DKK(t) in 1/s'
                    write(*,'(1p10E11.3)') Dqq1m(0:ik)/G_Q1(0:ik)
                    write(*,*) ' a0(t) in deg'
                    write(*,'(10f11.4)') asin(y(i,j,0:ik+1))*57.2957795
                    write(*,*) ' Daa(t) in 1/s'
                    write(*,'(1p10E11.3)') Daa1(k,0:ik+1)
                    write(*,*) ' T(y) in RE'
                    write(*,'(1p10E11.3)') tya(i,j,0:ik+1)
                    call CON_stop('IM: CIMI dies in diffuse_Q1')
                 endif
              enddo       ! end of k
!(11) Update PSD_Q
              PSD_Q(i,j,k,1:ik)=fnew(1:ik)
           enddo          ! end of k
        endif
     enddo             ! end of i
  enddo                ! end of j
  
  endif ! end of (.not.UseEnergyDiffusionTest)
  
  end subroutine diffuse_Q1


! ************************************************************************
!                          tridiagonal      
!
!  Subroutine solves inversion of tridiagonal matrix 
!   through Thomas's tridiagonal matrix algorithm.
!
!  b1*fi-1 + b2*fi + b3*fi+1 = b4,  i= 1,2,3,..,n 
!
!  Inputs : b1,b2,b3,b4,n
!  Outputs : f
! ************************************************************************
      subroutine tridiagonal(b1,b2,b3,b4,n,f)
      implicit none

      integer,intent(in) :: n
      real,intent(in) :: b1(n),b2(n),b3(n),b4(n)
      real,intent(out) :: f(n)
      real c0,c1(n),c2(n)
      integer i
 
      c1(1)=b3(1)/b2(1)
      c2(1)=b4(1)/b2(1)
      do i=2,n
         c0=b2(i)-b1(i)*c1(i-1)
         c1(i)=b3(i)/c0
         c2(i)=(b4(i)-b1(i)*c2(i-1))/c0
      enddo      

      f(n)=c2(n)
      do i=n-1,1,-1
         f(i)=c2(i)-c1(i)*f(i+1)
      enddo

      end subroutine tridiagonal


! ************************************************************************
!                        find_ompe_index       
!
! Find weights for linear interpolation of ompe
! ************************************************************************
subroutine find_ompe_index(OmpeTab,iOmpeTab,iompe,wompe)
  use ModCimiGrid,  ONLY: ir=>np,ip=>nt,ik=>nk
  use ModCimiTrace, ONLY: iba
  use CIMI_waves,   ONLY: ompe
  use ModCimi,      ONLY: MinLonPar,MaxLonPar
  implicit none

  ! Inputs
  real, dimension(:), intent(in) :: OmpeTab ! tabulated fpe/fce grid
  integer, intent(in) :: iOmpeTab ! dimension of tabulated fpe/fce grid
  ! Outputs
  integer, dimension(ir,ip), intent(out) :: iompe ! lower bracketing row
  real,    dimension(ir,ip), intent(out) :: wompe ! weight of row iompe+1
  ! Locals
  real :: ompe1
  integer :: i,j,iompe1

  iompe=1
  wompe=0.
  do j=MinLonPar,MaxLonPar ! start of j
     do i=1,iba(j)         ! start of i
        ompe1=ompe(i,j)                         ! fpe/fce
        call locate1(OmpeTab,iOmpeTab,ompe1,iompe1,'find_ompe_index')
        iompe1=max(1,min(iOmpeTab-1,iompe1))
            iompe(i,j)=iompe1
        wompe(i,j)=max(0.,min(1.,&
             (ompe1-OmpeTab(iompe1))/(OmpeTab(iompe1+1)-OmpeTab(iompe1))))
     enddo              ! end of i
  enddo                 ! end of j

  end subroutine find_ompe_index
!*****************************************************************************
  subroutine calc_Q2_only
  use CIMI_waves, only:  icL,icfpefce,icEnergy,icPa,&
                         ihL,ihfpefce,ihEnergy,ihPa,&
                         ckeV,hkeV,&
                         UseChorus, UseHiss
  use ModCimiGrid, only: MinIonEnergy,MaxIonEnergy,ElectronGridRatio
  implicit none

  real :: Qmin,Qmax,rQ
  real,dimension(0:iq+1) ::logEq
  integer :: i,j,k,m
!(1) Set variable Q2
  Qmin=MinIonEnergy*ElectronGridRatio*0.1  
  Qmax=MaxIonEnergy*ElectronGridRatio*10.
  rQ=10.**(log10(Qmax/Qmin)/iq)
  VarQ(0)=Qmin/rQ
  do k=1,iq+1
    VarQ(k)=VarQ(k-1)*rQ
  enddo
  Eq(0:iq+1)=VarQ(0:iq+1)
  logEq(:)=log(Eq(:))
  if (UseChorus) then
     allocate (cDqq1(icL,icfpefce,0:iq+1,icPa))
     allocate (cDqq2(icL,icfpefce,0:iq+1,icPa))
     allocate (E_Q2c(icL,icfpefce,0:iq+1,icPa))
     call interpol_D_coef_single(cDqq10,ckeV,logEq,&
                                 icL,icfpefce,icEnergy,icPa,cDqq1)
     call interpol_D_coef_single(cDqq20,ckeV,logEq,&
                                 icL,icfpefce,icEnergy,icPa,cDqq2)
     call interpol_D_coef_single(E_Q2c0,ckeV,logEq,&
                                 icL,icfpefce,icEnergy,icPa,E_Q2c,&
                                 IsCurveEnergy=.true.)
  endif
  if (UseHiss) then
     allocate (hDqq1(ihL,ihfpefce,0:iq+1,ihPa))
     allocate (hDqq2(ihL,ihfpefce,0:iq+1,ihPa))
     allocate (E_Q2h(ihL,ihfpefce,0:iq+1,ihPa))
     call interpol_D_coef_single(hDqq10,hkeV,logEq,&
                                 ihL,ihfpefce,ihEnergy,ihPa,hDqq1)
     call interpol_D_coef_single(hDqq20,hkeV,logEq,&
                                 ihL,ihfpefce,ihEnergy,ihPa,hDqq2)
     call interpol_D_coef_single(E_Q2h0,hkeV,logEq,&
                                 ihL,ihfpefce,ihEnergy,ihPa,E_Q2h,&
                                 IsCurveEnergy=.true.)
  endif
  end subroutine calc_Q2_only
  
!*****************************************************************************
!                           calc_Dqq    
!  Routine find grids (Q1,Q2) and calculates diffusion coefficients in (Q1,Q2).
!  DQQ = (Daa - DaE^2/Daa)(dQ/dE)**2 = (DKK - 2DKE^2/DKK)*(dQ/dE)**2
!
!  Q1=a0 (or K)
!  Q2 is chosen such that Dq1q2=0 [Albert and Young 2005; Camperol et al. 2013]
!
!  Note
!  All Daa,DaE,DEE due to all plasma waves at the same location should be 
!   taken into account, to determine (Q1,Q2)
!*****************************************************************************
  subroutine calc_DQQ
  use ModNumConst, only: pi=>cPi
  use ModCimiGrid, only: ir=>np,ip=>nt,ik=>nk,&
                         iProc, MinIonEnergy, MaxIonEnergy, ElectronGridRatio
  use CIMI_waves, only:  icL,icfpefce,icEnergy,icPa,&
                         ihL,ihfpefce,ihEnergy,ihPa,&
                         UseChorus, UseHiss,TypeChorus,TypeHiss,&
                         cLshell,cOmpe,ckeV,cPa,&
                         hLshell,hOmpe,hkeV,hPa,&
                         cDaa,cDaE,cDEE,&
                         hDaa,hDaE,hDEE
  !!use diagDiffCoef, only: iq,VarQ,E_Q2c,E_Q2h,cDqq1,cDqq2,hDqq1,hDqq2,&
  !!                        cSign,hSign,Dqq1K,Dqq2K,dQ2dEK,E_Q2K
  implicit none

  real Qmin,Qmax,rQ,logEq(0:iq+1)
  real,dimension(icL,icfpefce,0:iq+1,icPa) :: cDaa0,cDaE0,cDEE0
  real,dimension(ihL,ihfpefce,0:iq+1,ihPa) :: hDaa0,hDaE0,hDEE0
  integer j,k,m,k1,k2

!(1) Set variable Q2
   Qmin=MinIonEnergy*ElectronGridRatio*0.1  
   Qmax=MaxIonEnergy*ElectronGridRatio*10.
   rQ=10.**(log10(Qmax/Qmin)/iq)
   VarQ(0)=Qmin/rQ
   do k=1,iq+1
      VarQ(k)=VarQ(k-1)*rQ
   enddo
   Eq(0:iq+1)=VarQ(0:iq+1)
   logEq(:)=log(Eq(:))

  if (UseChorus) then
     allocate (cSign(icL,icfpefce,icEnergy,icPa))
     cSign(:,:,:,:)=sign(1.,cDaE(:,:,:,:))
     where (cDaE(:,:,:,:).eq.0.) cSign(:,:,:,:)=1.

!(2) interpolate diffusion coef. to same grids of Q
     call interpol_D_coef(cDaa,cDaE,cDEE,cSign,ckeV,logEq,&
                         icL,icfpefce,icEnergy,icPa,cDaa0,cDaE0,cDEE0)
     allocate (E_Q2c(icL,icfpefce,0:iq+1,icPa))
     allocate (cDqq1(icL,icfpefce,iq,icPa),cDqq2(icL,icfpefce,iq,icPa))

!(3) calculate energy crossponding to constant Q
     call calc_Q_curve(cDaa0,cDaE0,Eq,cPa*pi/180,&
                       icL,icfpefce,0,iq+1,icPa,E_Q2c,'chorus')

!(4) calculate Daa and Dqq2 at the fixed grids of (a0,Q2)
     call DaEtoDQQ(cDaa0,cDEE0,cDaE0,Eq,E_Q2c,VarQ,&
                   icL,icfpefce,iq,icPa,iq,&
                   cDqq1,cDqq2,'chorus')
  endif

!(5) Hiss
  if (UseHiss) then
     allocate (hSign(ihL,ihfpefce,ihEnergy,ihPa))
     hSign(:,:,:,:)=sign(1.,hDaE(:,:,:,:))
     where (hDaE(:,:,:,:).eq.0.) hSign(:,:,:,:)=1.
!(6) interpolate diffusion coef. to same grids of Q for hiss
     call interpol_D_coef(hDaa,hDaE,hDEE,hSign,hkeV,logEq,&
                          ihL,ihfpefce,ihEnergy,ihPa,hDaa0,hDaE0,hDEE0)
     allocate (E_Q2h(ihL,ihfpefce,0:iq+1,ihPa))
     allocate (hDqq1(ihL,ihfpefce,iq,ihPa),hDqq2(ihL,ihfpefce,iq,ihPa))

!(7) calculate energy crossponding to constant Q for hiss
     call calc_Q_curve(hDaa0,hDaE0,Eq,hPa*pi/180,&
                       ihL,ihfpefce,0,iq+1,ihPa,E_Q2h,'hiss')

!(8) calculate Daa and Dqq2 at the fixed grids of (a0,Q2) for hiss
     call DaEtoDQQ(hDaa0,hDEE0,hDaE0,Eq,E_Q2h,VarQ,&
                   ihL,ihfpefce,iq,ihPa,iq,&
                   hDqq1,hDqq2,'hiss')
  endif

  if (iProc.eq.0) then
     if (UseChorus) call write_Q2info(cDEE,cDaE,cDaa0,cDaE0,cDEE0,&
                                      cDqq1,cDqq2,&
                                      cLshell,cOmpe,ckeV,cPa,&
                                      icL,icfpefce,icEnergy,icPa,iq,&
                                      Eq,E_Q2c,&
                       'IM/plots/chorus_constQ.dat',&
                       'IM/plots/chorus_constQ2.dat',&
                       'IM/plots/D_LBchorus_QQ.dat')
     if (UseHiss) call write_Q2info(hDEE,hDaE,hDaa0,hDaE0,hDEE0,&
                                    hDqq1,hDqq2,&
                                    hLshell,hOmpe,hkeV,hPa,&
                                    ihL,ihfpefce,ihEnergy,ihPa,iq,&
                                    Eq,E_Q2h,&
                       'IM/plots/hiss_constQ.dat',&
                       'IM/plots/hiss_constQ2.dat',&
                       'IM/plots/D_hiss_QQ.dat')
  endif
  call interpol_D_coefK
  
  end subroutine calc_DQQ


!*****************************************************************************
!                           calc_Q_curve    
!  Routine calculates energy E(a,Q) corresponding to contant Q curve.
!*****************************************************************************
  subroutine calc_Q_curve(Daa,DaE,keV,a0,&
                          iL,ifpefce,iEnergy0,iEnergy,iPa,&
                          E,NameWave)
  use ModNumConst, only: pi=>cPi
  implicit none

  integer,intent(in) :: iL,ifpefce,iEnergy0,iEnergy,iPa
  real,dimension(iL,ifpefce,iEnergy0:iEnergy,iPa),intent(in) :: Daa,DaE
  real,intent(in) :: keV(iEnergy0:iEnergy),a0(iPa)
  real,intent(out) :: E(iL,ifpefce,iEnergy0:iEnergy,iPa)
  character(len=*),intent(in) :: NameWave
  real,allocatable :: da(:),keV1(:),dEda(:,:)
  real r,dEdam,dEda1,rMin
  integer i,j,k,m,m0,k1,k2,kk,iE
  
  iE=iEnergy-iEnergy0+1
!!!allocate (da(iPa-1))
  allocate (da(iPa))
  allocate (keV1(iE),dEda(iE,iPa))
 
  ! minimum E ratio between adjacent Q2 curves
  rMin=sqrt(keV(iEnergy0+1)/keV(iEnergy0))
  do m=1,iPa-1
     da(m)=a0(m+1)-a0(m)
  enddo
!!!
  da(iPa)=a0(iPa)-a0(iPa-1)
  
  keV1(1:iE)=keV(iEnergy0:iEnergy)

  do i=1,iL
    do j=1,ifpefce
        dEda(:,:)=0.
!    where(Daa(j,:,:).ne.0.) 
!       dEda(1:iE,1:iPa)=&
!            min(DaE(j,iEnergy0:iEnergy,1:iPa)/Daa(j,iEnergy0:iEnergy,1:iPa),DaEtoDaaMax)
!       dEda(1:iE,1:iPa)=&
!            max(dEda(1:iE,1:iPa),-1.0*DaEtoDaaMax)
!    end where

        do m=1,iPa
            do k=1,iE
            if (Daa(i,j,k+iEnergy0-1,m).ne.0.) then
                dEda(k,m)=&
                  min(DaE(i,j,k+iEnergy0-1,m)/Daa(i,j,k+iEnergy0-1,m),&
                      SlopeQ2Max)
                dEda(k,m)=&
                  max(dEda(k,m),-1.0*SlopeQ2Max)
            end if
            end do
        end do
           
        ! rk4 in log space ensures positive output
        do k=iEnergy0,iEnergy
            call rk4(log(keV(k)),da,log(keV1),a0,dEda(:,:),iE,iPa,&
                     E(i,j,k,:))
            E(i,j,k,:)=exp(E(i,j,k,:))
        enddo
        do m=2,iPa
            do k=iEnergy0+1,iEnergy
                E(i,j,k,m)=max(E(i,j,k,m),E(i,j,k-1,m)*rMin)
            enddo
        enddo
! make sure E is monotonically increasing
        do m=2,iPa
            m0=m-1
            do k=iEnergy-1,iEnergy0,-1
            k2=k+1
            if (E(i,j,k,m).ge.E(i,j,k2,m)) then
                write(*,*) ' E(a0,Q) calculation'
                write(*,'(a,3i3,a)') ' At i,j,k,m =',i,j,k,m,',  E(k-1)>E(k)'
                write(*,'(a,1p2E11.3)') ' E(i,j,k,1),E(i,j,k+1,1) =',&
                                                                E(i,j,k:k2,1)
                write(*,'(a,1p2E11.3)') ' E(i,j,k,m),E(i,j,k+1,m) =',&
                                                                E(i,j,k:k2,m)
                write(*,'(a,1p2E11.3)') ' DaE/Daa(k,m-1:m) =',dEda(k,m0:m)
                write(*,'(a,1p2E11.3)') ' DaE/Daa(k+1,m-1:m) =',&
                                                             dEda(k+1,m0:m)
                if (E(i,j,k2,m)/E(i,j,k,m).ge.0.97) then
                    !!E(j,k,m)=0.97*E(j,k2,m)
                else
                    call CON_stop('IM: CIMI dies in calc_Q_curve for '//&
                                                                    NameWave)
                    write(*,'(f6.2,a)') E(i,j,k2,m)/E(i,j,k,m)*100.,' %'
                endif
                call CON_stop('IM: CIMI dies in calc_Q_curve for '//NameWave)
                !!E1=E(j,k2,m)*r
                !!E(j,k,m)=E1
            endif
            enddo
        enddo
    enddo
  enddo
  
  deallocate (da,keV1,dEda)

  end subroutine calc_Q_curve


!*****************************************************************************
!                           DaEtoDQQ  
!  Routine calculates DQQ(a0,Q) at fixed grids of (a0,Q)
!   from Daa,DEE,DaE at fixed grids of (a0,E)
!*****************************************************************************
     subroutine DaEtoDQQ(Daa,DEE,DaE,keV,E,VarQ,&
                         iL,ifpefce,iEnergy,iPa,iq,&
                         Dqq1,Dqq2,NameWave)
     use ModCimi,       ONLY: MinLonPar,MaxLonPar
     use ModNumConst,   ONLY: cTiny
     implicit none

     ! Inputs
     integer,intent(in) :: iL,ifpefce,iEnergy,iPa,iq
     real,dimension(iL,ifpefce,0:iEnergy+1,iPa),intent(in) :: Daa,DEE,DaE
     real,dimension(iL,ifpefce,0:iq+1,iPa),intent(in) :: E
     real,intent(in) :: keV(0:iEnergy+1),VarQ(0:iq+1)
     character(len=*),intent(in) :: NameWave
     ! Outputs
     real,dimension(iL,ifpefce,iq,iPa),intent(out) :: Dqq1,Dqq2
     ! Locals
     real,dimension(iEnergy+2) ::  keVlog,logDaa,logDEE,logDaE
     real,dimension(0:iq+1) :: logE,VarQ2,E2
     real dQ(iq),Daa1,DaE1,DEE1,dQdE,DaE2,DaE2max,Dqq0,&
          logDaa1,logDaE1,logDEE1,Slope
     integer i,j,k,m

     Dqq1(:,:,:,:)=0.
     Dqq2(:,:,:,:)=0.
     keVlog(1:iEnergy+2)=log(keV(0:iEnergy+1))
     do k=1,iq
        dQ(k)=VarQ(k+1)-VarQ(k-1)
     enddo
     VarQ2(0:iq+1)=VarQ(0:iq+1)*VarQ(0:iq+1) 

     do i=1,iL
        do j=1,ifpefce
            do m=1,iPa
                E2(0:iq+1)=E(i,j,0:iq+1,m)*E(i,j,0:iq+1,m)
                !write(*,*) ' '
                !write(*,*) E(i,j,0:iq+1,m)
                logE(0:iq+1)=log(E(i,j,0:iq+1,m))
                logDaa(:)=-75.
                logDaE(:)=-75.
                logDEE(:)=-75.
                where(Daa(i,j,0:iEnergy+1,m).ne.0.) &
                    logDaa(1:iEnergy+2)=log(Daa(i,j,0:iEnergy+1,m))
                where(DaE(i,j,0:iEnergy+1,m).ne.0.) &
                    logDaE(1:iEnergy+2)=log(abs(DaE(i,j,0:iEnergy+1,m)))
                    !  in s^-1
                where(DEE(i,j,0:iEnergy+1,m).ne.0.) &
                    logDEE(1:iEnergy+2)=log(DEE(i,j,0:iEnergy+1,m))
                    !  in s^-1
                do k=1,iq
                    if (logE(k).ge.keVlog(1).and.&
                        logE(k).le.keVlog(iEnergy+2)) then
                        call lintp(keVlog(:),logDaa(:),iEnergy+2,logE(k),&
                                                           logDaa1,'DaEtoDQQ')
                        call lintp(keVlog(:),logDaE(:),iEnergy+2,logE(k),&
                                                           logDaE1,'DaEtoDQQ')
                        call lintp(keVlog(:),logDEE(:),iEnergy+2,logE(k),&
                                                           logDEE1,'DaEtoDQQ')
                        if (logDaa1.gt.-70.) then
                            Daa1=exp(logDaa1)
                        else
                            Daa1=0.
                        endif
                        if (logDEE1.gt.-70.) then
                            DEE1=exp(logDEE1)
                        else
                            DEE1=0.
                        endif
                        if (Daa1.gt.0..and.DEE1.gt.0.) then
                            if (logDaE1.gt.-70.) then
                            DaE1=exp(logDaE1)
                            else
                            DaE1=0.
                            endif
                        else
                            DaE1=0.
                        endif
                        Dqq1(i,j,k,m)=Daa1
                        if (Daa1.eq.0.) then
                            Dqq2(i,j,k,m)=DEE1*E2(k)/VarQ2(k)
                        else
                            DaE2=DaE1*DaE1
                            DaE2max=Daa1*DEE1
                            if (DaE2.gt.(1.0 - cTiny)*DaE2max) DaE2=DaE2max
                            ! slope of the const. Q2 curve (always positive)
                            Slope=min(sqrt(DaE2)/Daa1,SlopeQ2Max)
                            ! DEE - 2*s*DaE + s^2*Daa, which is DEE - DaE^2/Daa
                            ! where the slope is not limited
                            DQQ0=(DaE2max-DaE2)/Daa1 &
                                 +Daa1*(sqrt(DaE2)/Daa1-Slope)**2
                            dQdE=dQ(k)/(E(i,j,k+1,m)-E(i,j,k-1,m))
                            ! Dqq2/Q^2 in 1/s
                            Dqq2(i,j,k,m)=DQQ0*dQdE*dQdE*E2(k)/VarQ2(k)
                        endif
                        if (Dqq2(i,j,k,m).lt.0.) then
                            write(*,*) ' Dqq2 has to be positive definite!'
                            write(*,'(a,3i3,a,1p5E11.3)')&
                            ' At i,j,k,m =',i,j,k,m,', DQQ,Daa,DEE,DaE =',&
                            Dqq2(i,j,k,m),Daa1,DEE1,DaE1,DEE1-DaE1*DaE1/Daa1
                            call CON_stop('IM: CIMI dies in &
                                           mapping DaE to Dqq for '//NameWave)
                        endif
                    endif
                enddo
            enddo
        enddo
     enddo

     end subroutine DaEtoDQQ
!*****************************************************************************
!                         interpol_D_coef_single
!  Routine interpolates Daa,DaE,DEE to Q2(m=1) energy grids
!   where Q2 = E at a0 = a0(m=1)
!  For energies (IsCurveEnergy=.true.): Values outside the
!  table the edge curve is scaled with Q2 instead of set to 0 
!*****************************************************************************
     subroutine interpol_D_coef_single(D,&
                                keV,logE,&
                                iL,ifpefce,iEnergy,iPa,&
                                D0,IsCurveEnergy)
     use ModCimiUtil, ONLY: lintp1IM
     implicit none

     ! Inputs
     integer,intent(in) :: iL,ifpefce,iEnergy,iPa
     real,dimension(:,:,:,:),intent(in) :: D
     real,intent(in) :: keV(iEnergy),logE(0:iq+1)
     logical,intent(in),optional :: IsCurveEnergy
     ! Outputs
     real,dimension(iL,ifpefce,0:iq+1,iPa),intent(out) :: D0
     ! Locals
     real,dimension(iEnergy) :: keVlog,logDoo
     real minDoo
     logical :: IsEnergy
     integer i,j,k,m

     IsEnergy=.false.
     if (present(IsCurveEnergy)) IsEnergy=IsCurveEnergy

     keVlog=log(keV)
     D0(:,:,:,:)=0.
     do i=1,iL
        do j=1,ifpefce
            do m=1,iPa
                if (IsEnergy) then
                   ! ensure good value
                   logDoo(:)=log(max(D(i,j,:,m),tiny(1.)))
                   do k=0,iq+1
                      if (logE(k).le.keVlog(1)) then
                         ! below the table: scale the lowest curve with Q2
                         D0(i,j,k,m)=exp(logE(k)+logDoo(1)-keVlog(1))
                      elseif (logE(k).ge.keVlog(iEnergy)) then
                         ! above the table: scale the highest curve with Q2
                         D0(i,j,k,m)=exp(logE(k)+logDoo(iEnergy) &
                              -keVlog(iEnergy))
                      else
                         call lintp1IM(keVlog,logDoo,iEnergy,logE(k),&
                              D0(i,j,k,m),.false.)
                         D0(i,j,k,m)=exp(D0(i,j,k,m))
                      endif
                   enddo
                   CYCLE
                endif

                if (.not.any(D(i,j,:,m).gt.0.)) CYCLE ! skip loop if not needed
                minDoo=minval(D(i,j,:,m),D(i,j,:,m).gt.0.)
                minDoo=log(minDoo)
                logDoo(:)=-115.
                where(D(i,j,:,m).gt.0.) logDoo(:)=log(D(i,j,:,m))
                do k=0,iq+1
                    ! linear interpolation in log-log space
                    call lintp1IM(keVlog,logDoo,iEnergy,logE(k),D0(i,j,k,m),&
                                  .true.)
                    ! cap extrapolation to 10x the edge value
                    if (logE(k).lt.keVlog(1)) then
                        D0(i,j,k,m)=min(D0(i,j,k,m),logDoo(1)+log(10.))
                    elseif (logE(k).gt.keVlog(iEnergy)) then
                        D0(i,j,k,m)=min(D0(i,j,k,m),&
                                        logDoo(iEnergy)+log(10.))
                    endif
                    if (D0(i,j,k,m).ge.minDoo) then
                        D0(i,j,k,m)=exp(D0(i,j,k,m))
                    else
                        D0(i,j,k,m)=0.
                    endif
                enddo
            enddo
        enddo
     enddo
     end subroutine interpol_D_coef_single

!*****************************************************************************
!                         interpol_D_coef
!  Routine interpolates Daa,DaE,DEE to Q2(m=1) energy grids
!   where Q2 = E at a0 = a0(m=1)
!*****************************************************************************
     subroutine interpol_D_coef(Daa,DaE,DEE,xSign,&
                                keV,logE,&
                                iL,ifpefce,iEnergy,iPa,&
                                Daa0,DaE0,DEE0)
     use ModCimi,    ONLY: MinLonPar,MaxLonPar
     implicit none

     ! Inputs
     integer,intent(in) :: iL,ifpefce,iEnergy,iPa
     real,dimension(:,:,:,:),intent(in) :: Daa,DaE,DEE,xSign
     real,intent(in) :: keV(iEnergy),logE(0:iq+1)
     ! Outputs
     real,dimension(iL,ifpefce,0:iq+1,iPa),intent(out) :: Daa0,DaE0,DEE0
     ! Locals
     real,dimension(iEnergy) :: keVlog,logDoo
     real minDoo,sign1,DaEmax,dE,dE2
     integer i,j,k,m,kk

     keVlog=log(keV)
     Daa0(:,:,:,:)=0.   
     DaE0(:,:,:,:)=0.   
     DEE0(:,:,:,:)=0.   
     do i=1,iL
        do j=1,ifpefce
            do m=1,iPa
!(1) interpolate Daa
                minDoo=minval(Daa(i,j,:,m),Daa(i,j,:,m).gt.0.)
                minDoo=log(minDoo)
                logDoo(:)=-115.
                where(Daa(i,j,:,m).gt.0.) logDoo(:)=log(Daa(i,j,:,m))
                do k=0,iq+1
                ! linear interpolation
                    call lintp(keVlog,logDoo,iEnergy,logE(k),Daa0(i,j,k,m),&
                                'interpol_D_coef')
                    if (Daa0(i,j,k,m).ge.minDoo) then
                        Daa0(i,j,k,m)=exp(Daa0(i,j,k,m))
                    else
                        Daa0(i,j,k,m)=0.
                    endif
                enddo
!(2) interpolate DEE
                minDoo=minval(DEE(i,j,:,m),DEE(i,j,:,m).gt.0.)
                minDoo=log(minDoo)
                logDoo(:)=-115.
                where(DEE(i,j,:,m).gt.0.) logDoo(:)=log(DEE(i,j,:,m))
                do k=0,iq+1
                ! linear interpolation
                    call lintp(keVlog,logDoo,iEnergy,logE(k),DEE0(i,j,k,m),&
                                'interpol_D_coef')
                    if (DEE0(i,j,k,m).ge.minDoo) then
                        DEE0(i,j,k,m)=exp(DEE0(i,j,k,m))
                    else
                        DEE0(i,j,k,m)=0.
                    endif
                enddo
!(3) interpolate DaE
                minDoo=minval(abs(DaE(i,j,:,m)),abs(DaE(i,j,:,m)).gt.0.)
                minDoo=log(minDoo)
                logDoo(:)=-115.
                where(abs(DaE(i,j,:,m)).gt.0.) &
                                            logDoo(:)=log(abs(DaE(i,j,:,m)))
                do k=0,iq+1
                ! linear interpolation
                    call lintp(keVlog,logDoo,iEnergy,&
                                    logE(k),DaE0(i,j,k,m),'interpol_D_coef')
                    call lintp(keVlog,xSign(i,j,:,m),iEnergy,&
                                            logE(k),sign1,'interpol_D_coef')
                    if (DaE0(i,j,k,m).ge.minDoo) then
                            DaE0(i,j,k,m)=sign(exp(DaE0(i,j,k,m)),sign1)
                    else
                        DaE0(i,j,k,m)=0.
                    endif
                ! DaE < sqrt(Daa * DEE)
                    if (Daa0(i,j,k,m).eq.0..or.DEE0(i,j,k,m).eq.0.) then
                        DaE0(i,j,k,m)=0.
                    else
                        DaEmax=sqrt(Daa0(i,j,k,m)*DEE0(i,j,k,m))
                        if (abs(DaE0(i,j,k,m)).gt.DaEmax) &
                                              DaE0(i,j,k,m)=sign(DaEmax,sign1)
                    endif
                enddo
            enddo
        enddo
     enddo
     end subroutine interpol_D_coef


!*****************************************************************************
!                         interpol_D_coefK
!  Routine interpolates Dqq1,Dqq2 from a0=1,...,89 to K grids
!      and calculates jacobian dQ2/dE
!*****************************************************************************
  subroutine interpol_D_coefK
  use ModCimiGrid, only: ir=>np,ip=>nt,MinLonPar,MaxLonPar
  use CIMI_waves, only: icL,icfpefce,icPa,ihL,ihfpefce,ihPa,&
                        UseChorus,UseHiss,TypeChorus,TypeHiss,&
                        cLShell,cOmpe,cPa,hLShell,hOmpe,hPa
  use ModCimiTrace, only: iba
  implicit none

  ! lower bracketing fpe/fce table row and weight of the row above it
  integer,dimension(ir,ip) :: icfpefce0,ihfpefce0
  real,   dimension(ir,ip) :: wcfpefce0,whfpefce0
  integer :: i,j

  if (UseChorus) call find_ompe_index(cOmpe,icfpefce,icfpefce0,wcfpefce0)
  if (UseHiss)   call find_ompe_index(hOmpe,ihfpefce,ihfpefce0,whfpefce0)

  ! find Lpp(1:nt)
  call find_loc_plasmapause

  ! Tables are passed as (:,:,1:iq,:) sections because calc_Q2_only
  ! allocates the Q dimension as 0:iq+1 and calc_DQQ as 1:iq
  do j=MinLonPar,MaxLonPar
     do i=1,iba(j)
!(1) chorus outside the plasmasphere
        if (UseChorus.and..not.IsPlasmasphere_C(i,j)) &
             call interpol_D_coefK_cell(i,j,icfpefce0(i,j),wcfpefce0(i,j),&
             cDqq1(:,:,1:iq,:),cDqq2(:,:,1:iq,:),E_Q2c(:,:,1:iq,:),&
             cLShell,icL,cPa,icPa,TypeChorus,'E_Q2c')
!(2) hiss inside the plasmasphere
        if (UseHiss.and.IsPlasmasphere_C(i,j)) &
             call interpol_D_coefK_cell(i,j,ihfpefce0(i,j),whfpefce0(i,j),&
             hDqq1(:,:,1:iq,:),hDqq2(:,:,1:iq,:),E_Q2h(:,:,1:iq,:),&
             hLShell,ihL,hPa,ihPa,TypeHiss,'E_Q2h')
     enddo
  enddo

  ! E_Q2K, dQ2dEK and the field have changed: rebuild the cached quantities
  call set_diag_diff_cache

  end subroutine interpol_D_coefK

!*****************************************************************************
!                         interpol_D_coefK_cell
!  Helper for interpol_D_coefK: interpolates one (i,j) cell's Dqq1, Dqq2,
!  E_Q2 from the table pitch angle grid (and L grid for 'BU' tables) to the
!  K grid, and calculates the jacobian dQ2/dE. fpe/fce is interpolated linearly
!
!  Equivalent to the per-point lintp ('UCLA') / lintp2IM(...,.false.) ('BU')
!  calls, but the bracketing indices and weights are found once per pitch
!  angle (and once per cell in L) and applied to all iq energies at once.
!*****************************************************************************
  subroutine interpol_D_coefK_cell(i,j,iRow,w,Dqq1T,Dqq2T,ET,&
       LTab,nL,PaTab,nPa,TypeTable,NameTable)
  use ModNumConst, only: pi=>cPi
  use ModCimiGrid, only: ik=>nk
  use ModCimiTrace, only: y=>sinA,ro
  use ModCimiUtil, only: locate1IM
  implicit none

  integer,intent(in) :: i,j,iRow,nL,nPa
  real,intent(in) :: w
  ! tables (L, fpe/fce, Q=1:iq, pitch angle)
  real,intent(in) :: Dqq1T(:,:,:,:),Dqq2T(:,:,:,:),ET(:,:,:,:)
  real,intent(in) :: LTab(:),PaTab(:)
  character(len=*),intent(in) :: TypeTable,NameTable

  real a0(0:ik+1),t,tL,dQ(iq),Elow(iq),Ehigh(iq)
  integer k,m,m1,m2,ia,iL,iL1,iRow1,kBad(2)

  dQ(2:iq-1)=VarQ(3:iq)-VarQ(1:iq-2)
  a0(0:ik+1)=asin(y(i,j,0:ik+1))*180./pi
  ! upper fpe/fce row
  iRow1=min(iRow+1,size(ET,2))

!(a) L bracket and weight for this cell (clamped, as lintp2IM with .false.)
  iL=1
  iL1=1
  tL=0.
  if (TypeTable.eq.'BU' .and. nL.gt.1) then
     call locate1IM(LTab,nL,ro(i,j),iL)
     iL=max(1,min(nL-1,iL))
     iL1=iL+1
     tL=(ro(i,j)-LTab(iL))/(LTab(iL1)-LTab(iL))
     tL=max(0.,min(1.,tL))
  endif

  m1=ik+1
  m2=0
  do m=0,ik+1
     if (a0(m).lt.PaTab(1).or.a0(m).gt.PaTab(nPa)) CYCLE
     if (m.le.m1) m1=m
     if (m.ge.m2) m2=m
     ! PaTab(ia) <= a0 <= PaTab(ia+1)
     ia=1
     do while (ia.lt.nPa-1 .and. PaTab(ia+1).le.a0(m))
        ia=ia+1
     enddo
     t=(a0(m)-PaTab(ia))/(PaTab(ia+1)-PaTab(ia))
!(b) interpolate Dqq1, Dqq2, E_Q2 to y grids
     ! Do all interp in log space for accuracy
     Dqq1K(i,j,1:iq,m)= &
          blend_logD(binterp_D(Dqq1T,iRow), binterp_D(Dqq1T,iRow1), w)
     Dqq2K(i,j,1:iq,m)= &
          blend_logD(binterp_D(Dqq2T,iRow), binterp_D(Dqq2T,iRow1), w)
     Elow=binterp_D(ET,iRow)
     Ehigh=binterp_D(ET,iRow1)
     ! This interp in log space
     E_Q2K(i,j,1:iq,m)=Elow*(Ehigh/Elow)**w
  enddo

!(c) sanity checks over the whole cell
  if (m2.ge.m1) then
     if (any(Dqq1K(i,j,1:iq,m1:m2).ne.Dqq1K(i,j,1:iq,m1:m2)).or. &
          any(Dqq1K(i,j,1:iq,m1:m2).lt.0.)) then
        kBad=minloc(Dqq1K(i,j,1:iq,m1:m2),&
             Dqq1K(i,j,1:iq,m1:m2).ne.Dqq1K(i,j,1:iq,m1:m2).or.&
             Dqq1K(i,j,1:iq,m1:m2).lt.0.)
        write(*,*) NameTable
        write(*,*) 'i,j,k,m =',i,j,kBad(1),kBad(2)+m1-1
        write(*,*) 'Dqq1K =',Dqq1K(i,j,kBad(1),kBad(2)+m1-1)
        call CON_stop('IM: CIMI dies in '//'interpol_D_coefK')
     endif
     if (any(Dqq2K(i,j,1:iq,m1:m2).ne.Dqq2K(i,j,1:iq,m1:m2)).or. &
          any(Dqq2K(i,j,1:iq,m1:m2).lt.0.)) then
        kBad=minloc(Dqq2K(i,j,1:iq,m1:m2),&
             Dqq2K(i,j,1:iq,m1:m2).ne.Dqq2K(i,j,1:iq,m1:m2).or.&
             Dqq2K(i,j,1:iq,m1:m2).lt.0.)
        write(*,*) NameTable
        write(*,*) 'i,j,k,m =',i,j,kBad(1),kBad(2)+m1-1
        write(*,*) 'Dqq2K =',Dqq2K(i,j,kBad(1),kBad(2)+m1-1)
        call CON_stop('IM: CIMI dies in '//'interpol_D_coefK')
     endif
     if (any(E_Q2K(i,j,1:iq,m1:m2).ne.E_Q2K(i,j,1:iq,m1:m2)).or. &
          any(E_Q2K(i,j,1:iq,m1:m2).le.0.)) then
        kBad=minloc(E_Q2K(i,j,1:iq,m1:m2),&
             E_Q2K(i,j,1:iq,m1:m2).ne.E_Q2K(i,j,1:iq,m1:m2).or.&
             E_Q2K(i,j,1:iq,m1:m2).le.0.)
        k=kBad(1)
        write(*,*) NameTable
        write(*,*) 'i,j,k,m =',i,j,k,kBad(2)+m1-1
        write(*,*) 'E_Q2K =',E_Q2K(i,j,k,kBad(2)+m1-1)
        write(*,*) 'a0 (=asin(sinA(i,j,:))'
        write(*,'(10f8.3)') a0
        write(*,*) 'Pa table'
        write(*,'(10f8.3)') PaTab(1:nPa)
        write(*,*) NameTable//' (iL,iRow:iRow+1,k,:), w =',w
        write(*,'(1p9E13.5)') ET(iL,iRow,k,:)
        write(*,'(1p9E13.5)') ET(iL,iRow1,k,:)
        call CON_stop('IM: CIMI dies in '//'interpol_D_coefK')
     endif
  endif

!(d) assign Dqq1, Dqq2, where <1 deg and >89 deg
  do m=0,m1-1
     Dqq1K(i,j,:,m)=Dqq1K(i,j,:,m1)
     Dqq2K(i,j,:,m)=Dqq2K(i,j,:,m1)
     E_Q2K(i,j,:,m)=E_Q2K(i,j,:,m1)
  enddo         ! end of m
  do m=m2+1,ik+1
     Dqq1K(i,j,:,m)=Dqq1K(i,j,:,m2)
     Dqq2K(i,j,:,m)=Dqq2K(i,j,:,m2)
     E_Q2K(i,j,:,m)=E_Q2K(i,j,:,m2)
  enddo         ! end of m

!(e) Calculate jacobian dQ2/dE
  do m=0,ik+1
     dQ2dEK(i,j,2:iq-1,m)=dQ(2:iq-1)/(E_Q2K(i,j,3:iq,m)-E_Q2K(i,j,1:iq-2,m))
  enddo
  dQ2dEK(i,j,1,0:ik+1)=dQ2dEK(i,j,2,0:ik+1)
  dQ2dEK(i,j,iq,0:ik+1)=dQ2dEK(i,j,iq-1,0:ik+1)

  contains
    !-------------------------------------------------------------------------
    function binterp_D(Table,iR) result(v)
      ! bilinear interp in log space for single fpe/fce row
      real,intent(in) :: Table(:,:,:,:)
      integer,intent(in) :: iR
      real :: v(iq)
      real :: Corner_I(4), Weight_I(4)
      integer :: kq
      Weight_I = [(1.-tL)*(1.-t), (1.-tL)*t, tL*(1.-t), tL*t]
      do kq=1,iq
         Corner_I = [Table(iL ,iR,kq,ia), Table(iL ,iR,kq,ia+1), &
                     Table(iL1,iR,kq,ia), Table(iL1,iR,kq,ia+1)]
         if (all(Corner_I > 0. .or. Weight_I <= 0.)) then
            v(kq)=exp(sum(Weight_I*log(max(Corner_I,tiny(1.)))))
         else
            v(kq)=sum(Weight_I*Corner_I)
         endif
      enddo
    end function binterp_D
    !-------------------------------------------------------------------------
    function blend_logD(Dlow,Dhigh,wHigh) result(v)
      ! interpolate between fpe/fce rows in log space, preventing negatives/nans
      real,intent(in) :: Dlow(iq), Dhigh(iq), wHigh
      real :: v(iq)
      where ((Dlow > 0. .or. wHigh >= 1.) .and. (Dhigh > 0. .or. wHigh <= 0.))
         v=exp((1.-wHigh)*log(max(Dlow,tiny(1.))) &
              + wHigh*log(max(Dhigh,tiny(1.))))
      elsewhere
         v=(1.-wHigh)*Dlow + wHigh*Dhigh
      end where
    end function blend_logD
  end subroutine interpol_D_coefK_cell


!*****************************************************************************
!                           mapPSDtoQ 
!  Routine maps PSD to fixed grids of (K,Q) from (K,V)
!*****************************************************************************
  subroutine mapPSDtoQ
  use ModCimiPlanet, only: ijs=>nspec,&  ! ijs = ns
                           NameSpeciesExtension_I
  use ModCimiGrid, only: ir=>np,ip=>nt,iw=>nm,ik=>nk,&
                         MinLonPar,MaxLonPar
  use ModCimiInitialize, only: xjac
  use CIMI_waves, only: UseChorus, UseHiss,&
                     CHpower,HIpower  
  use ModCimiTrace, only: iba,y=>sinA,ekev
  use ModCimi, only: f2
  !use ModCimi,       ONLY: MinLonPar,MaxLonPar
  !!use diagDiffCoef, only: iq,E_Q2K,PSD_Q,iLpp
  implicit none

  real logEQ,logPSD1,EQ,dE,dE2
  real,dimension(iw) :: ekev0,psd0,logPSD,logEkeV,b,c,d
  integer n,i,j,k,m,nel,k1,k2,jb
  logical DoMapping


!(-1) Find the "n" corresponds to electrons, nel 
  nel=0
  do n=1,ijs
     if (NameSpeciesExtension_I(n).eq.'_e') nel=n
  enddo

!(0) snap a copy of the untransformed PSD to add the difference to later
  !do j=1,ip
  do j=MinLonPar,MaxLonPar
     do i=1,iba(j)
        do m=1,ik
           PSDcopy(i,j,1:iw,m) = f2(i,j,1:iw,m,nel)/xjac(i,1:iw,nel)
        enddo
     enddo
  enddo

  do j=MinLonPar,MaxLonPar
     do i=1,iba(j)
        DoMapping=.False.
        if (UseChorus .and..not.IsPlasmasphere_C(i,j)) then
           DoMapping=.True.
           ! no mapping if CHpower =< 0.
           if (CHpower(i,j).le.0.) DoMapping=.False.
        else if (UseHiss.and.IsPlasmasphere_C(i,j)) then
           DoMapping=.True.
           ! no mapping if HIpower =< 0.
           if (HIpower(i,j).le.0.) DoMapping=.False.
        endif
        if (DoMapping) then
           do m=1,ik
              psd0(:)=f2(i,j,1:iw,m,nel)/xjac(i,1:iw,nel)
              where(psd0(:).ge.1.e-50) logPSD(:)=log(psd0)
              where(psd0(:).lt.1.e-50) logPSD(:)=-50.
              k1=kRangeMapQ_IIC(1,m,i,j)
              k2=kRangeMapQ_IIC(2,m,i,j)
              do k=k1,k2
! !(2) map PSD to fixed Q2 grids
                 jb=iBracketMapQ_IIC(k,m,i,j)
                 logPSD1=(logPSD(jb)*WeightMapQLow_IIC(k,m,i,j) &
                      + logPSD(jb+1)*WeightMapQHigh_IIC(k,m,i,j)) &
                      /DeltaMapQ_IIC(k,m,i,j)
                 PSD_Q(i,j,k,m)=exp(logPSD1)
              enddo      ! end of k
!(3) fill PSD beyond interpolation ranges
              PSD_Q(i,j,1:k1,m)=PSD_Q(i,j,k1,m)
              PSD_Q(i,j,k2:iq,m)=PSD_Q(i,j,k2,m)
           enddo         ! end of m
        endif            ! end of DoMapping
     enddo               ! end of i
  enddo                  ! end of j
!(4) snap a copy of the transformed PSD to take a difference later
  PSD_Qcopy(:,:,:,:) = PSD_Q(:,:,:,:)

  end subroutine mapPSDtoQ


!*****************************************************************************
!                           mapPSDtoE 
!  Routine maps PSD to fixed grids of (K,V) from (K,Q)
!*****************************************************************************
  subroutine mapPSDtoE
  use ModConst, only: cLightSpeed, cElectronCharge
  use ModCimiPlanet, only: ijs=>nspec,&   ! ns=ijs
                           NameSpeciesExtension_I,amu_I
  use ModCimiGrid, only: ir=>np,ip=>nt,iw=>nm,ik=>nk,&
                         MinLonPar,MaxLonPar
  use ModCimiInitialize, only: xjac,xmm
  use CIMI_waves, only: UseChorus, UseHiss,&
                     CHpower,HIpower  
  use ModCimiTrace, only: iba,y=>sinA,ekev
  use ModCimi, only: f2
  !use ModCimi,       ONLY: MinLonPar,MaxLonPar
  !!use diagDiffCoef, only: iq,E_Q2K,PSD_Q,iLpp
  implicit none

  real dPSD,E0,E02,MperP2
  real,dimension(iq) :: EQ,dPSD_Q
  real :: dPSD_E(iw), EdgeM_I(0:iw), WidthM_I(iw)
  integer n,i,j,k,m,nel,l,kT
  logical DoMapping

  nel=0
  do n=1,ijs
     if (NameSpeciesExtension_I(n).eq.'_e') nel=n
  enddo

  E0=1.673e-27*amu_I(nel)*cLightSpeed*cLightSpeed &
                       /1000./cElectronCharge ! in keV
  E02=2.*E0

  ! Calculate edges of M cells for conservative remapping from Q2 to M
  do k=0,iw
     EdgeM_I(k)=sqrt(xmm(k,nel)*xmm(k+1,nel))**1.5
  enddo
  WidthM_I(1:iw)=EdgeM_I(1:iw)-EdgeM_I(0:iw-1)

  do j=MinLonPar,MaxLonPar
     do i=1,iba(j)
        DoMapping=.False.
        if (UseChorus.and..not.IsPlasmasphere_C(i,j)) then
           DoMapping=.True.
           ! no mapping if CHpower =< 0.
           if (CHpower(i,j).le.0.) DoMapping=.False.
        else if (UseHiss.and.IsPlasmasphere_C(i,j)) then
           DoMapping=.True.
           ! no mapping if HIpower =< 0.
           if (HIpower(i,j).le.0.) DoMapping=.False.
        endif
        if (DoMapping) then
           do m=1,ik
              ! Change of PSD due to diffusion in (Q1,Q2)
              dPSD_Q(:) = PSD_Q(i,j,1:iq,m)-PSD_Qcopy(i,j,1:iq,m)

              !(1) Conservative remapping of dPSD from Q2 cells to M cells
              ! Put's remapped values into dPSD_E
              dPSD_E=0.
              do l=1,nOverlapMapE_IC(m,i,j)
                 kT=iTargetMapE_IIC(l,m,i,j)
                 dPSD_E(kT)=dPSD_E(kT) &
                      +dPSD_Q(iSourceMapE_IIC(l,m,i,j))*OverlapMapE_IIC(l,m,i,j)
              enddo
              dPSD_E=dPSD_E/WidthM_I

              do k=2,iw    ! keep PSD(k=1) unchanged during mapping
                 dPSD=dPSD_E(k)
                 if (dPSD.eq.0.) CYCLE
                 if ((PSDcopy(i,j,k,m)+dPSD).lt.1.e-60) then
                    f2(i,j,k,m,nel) = 1.e-60*xjac(i,k,nel)
                 else
                    f2(i,j,k,m,nel) = (PSDcopy(i,j,k,m)+dPSD)*xjac(i,k,nel)
                 endif
              enddo      ! end of k
           enddo         ! end of m
        endif            ! end of DoMapping
     enddo            ! end of i
  enddo               ! end of j
                    
  end subroutine mapPSDtoE


!*****************************************************************************
!                           set_diag_diff_cache
!  Calculate everything that can be done once per field update
!*****************************************************************************
  subroutine set_diag_diff_cache
  use ModConst, only: cLightSpeed, cElectronCharge
  use ModCimiPlanet, only: re_m, ijs=>nspec, NameSpeciesExtension_I, amu_I
  use ModCimiGrid, only: MinLonPar,MaxLonPar
  use ModCimiInitialize, only: xmm,xk
  use CIMI_waves, only: UseChorus, UseHiss
  use ModCimiTrace, only: iba,bo,bm,ro,tya,y=>sinA
  implicit none

  real E0,E02,EdgeM_I(0:iw),VarK(0:ik+1),bm1(0:ik+1),sina,cosa
  integer n,i,j,k,m,nel
  !---------------------------------------------------------------------------
  nel=0
  do n=1,ijs
     if (NameSpeciesExtension_I(n).eq.'_e') nel=n
  enddo
  E0=1.673e-27*amu_I(nel)*cLightSpeed*cLightSpeed &
                       /1000./cElectronCharge ! in keV
  E02=2.*E0
  do k=0,iw
     EdgeM_I(k)=sqrt(xmm(k,nel)*xmm(k+1,nel))**1.5
  enddo
  VarK(0:ik+1)=xk(0:ik+1)/re_m  ! K in T^0.5 RE

  do j=MinLonPar,MaxLonPar
     do i=1,iba(j)
        if (.not.((UseChorus.and..not.IsPlasmasphere_C(i,j)) .or. &
             (UseHiss.and.IsPlasmasphere_C(i,j)))) CYCLE

        call set_map_q_cell(i,j,nel)
        call set_map_e_cell(i,j,nel,E02,EdgeM_I)

        do m=0,ik+1
           GQ2_IIC(:,m,i,j)=(E_Q2K(i,j,1:iq,m)+E0) &
                *sqrt(E_Q2K(i,j,1:iq,m)*(E_Q2K(i,j,1:iq,m)+E02)) &
                /dQ2dEK(i,j,1:iq,m)*VarQ(1:iq)
        enddo

        ! G_a, -dK/da/K and Jacobian G_Q1 for diffuse_Q1
        bm1(1:ik)=bm(i,j,1:ik)
        bm1(0)=bo(i,j)/y(i,j,0)**2
        bm1(ik+1)=bo(i,j)/y(i,j,ik+1)**2
        do m=0,ik+1
           sina=y(i,j,m)
           cosa=sqrt(1.-sina*sina)
           Ga_IC(m,i,j)=tya(i,j,m)*sina*cosa             ! T(a0)sin2a0/2
           ! note: Tya is normalized in 1/4 bounce versus
           !       VarK or si is in 1/2 bounce.
           dKdaK_IC(m,i,j)=2.*ro(i,j)*sqrt(bm1(m)) &
                *cosa/sina*tya(i,j,m)/VarK(m)           ! -dK/da/K
           GQ1_IC(m,i,j)=Ga_IC(m,i,j)/dKdaK_IC(m,i,j)
        enddo
     enddo
  enddo

  end subroutine set_diag_diff_cache

!*****************************************************************************
!                           set_map_q_cell
!  Find mapping coefficients for each cell for MapPSDtoQ
!*****************************************************************************
  subroutine set_map_q_cell(i,j,nel)
  use ModCimiTrace, only: ekev,iw2
  implicit none
  integer,intent(in) :: i,j,nel

  real ekev0(iw),logEkeV(iw),x1,d
  integer m,k,k1,k2,jb,nTop
  !---------------------------------------------------------------------------
  do m=1,ik
     ! only go up to valid M cells (iw2)
     nTop=max(2,iw2(m,nel))
     ekev0(:)=ekev(i,j,1:iw,m,nel)
     logEkeV(:)=log(ekev0)
     call locate1(E_Q2K(i,j,:,m),iq,ekev0(1   ),k1,'mapPSDtoQ')
     call locate1(E_Q2K(i,j,:,m),iq,ekev0(nTop),k2,'mapPSDtoQ')
     k1=k1+1
     call check_increasing(logEkeV,iw,'mapPSDtoQ')
     kRangeMapQ_IIC(1,m,i,j)=k1
     kRangeMapQ_IIC(2,m,i,j)=k2
     ! log(E_Q2K) increases with k, so the bracket jb only moves up
     jb=1
     do k=k1,k2
        x1=log(E_Q2K(i,j,k,m))
        if (x1.lt.logEkeV(1))  x1=logEkeV(1)
        if (x1.gt.logEkeV(nTop)) x1=logEkeV(nTop)
        if (x1.le.logEkeV(jb)) jb=1      ! x decreased: restart the search
        do while (jb.lt.nTop-1 .and. x1.gt.logEkeV(jb+1))
           jb=jb+1
        enddo
        ! logEkeV(jb) < x1 <= logEkeV(jb+1) (jb=1 if x1 <= logEkeV(1))
        iBracketMapQ_IIC(k,m,i,j)=jb
        d=logEkeV(jb+1)-logEkeV(jb)
        if (d.ne.0) then
           WeightMapQLow_IIC(k,m,i,j)=logEkeV(jb+1)-x1
           WeightMapQHigh_IIC(k,m,i,j)=x1-logEkeV(jb)
           DeltaMapQ_IIC(k,m,i,j)=d
        else
           ! (y(jb)+y(jb+1))/2, as in lintp
           WeightMapQLow_IIC(k,m,i,j)=1.
           WeightMapQHigh_IIC(k,m,i,j)=1.
           DeltaMapQ_IIC(k,m,i,j)=2.
        endif
     enddo
  enddo

  end subroutine set_map_q_cell

!*****************************************************************************
!                           set_map_e_cell
!  Find mapping coefficients for each cell for MapPSDtoE
!*****************************************************************************
  subroutine set_map_e_cell(i,j,nel,E02,EdgeM_I)
  use ModCimiInitialize, only: xmm
  use ModCimiTrace, only: ekev,iw2
  implicit none
  integer,intent(in) :: i,j,nel
  real,intent(in) :: E02,EdgeM_I(0:iw)

  real EdgeQ_I(0:iq),MperP2,EdgeLow,EdgeHigh
  integer m,iSource,iTarget,l,nTop
  !---------------------------------------------------------------------------
  do m=1,ik
     ! map changes back only to the valid M cells (up to iw2) of this K
     nTop=max(2,iw2(m,nel))
     MperP2=xmm(iw,nel)/(ekev(i,j,iw,m,nel)*(ekev(i,j,iw,m,nel)+E02))
     call calc_q_edges(E_Q2K(i,j,1:iq,m),iq,E02,MperP2,EdgeQ_I)
     l=0
     iSource=1
     iTarget=1
     do while (iSource.le.iq .and. iTarget.le.nTop)
        EdgeLow=max(EdgeQ_I(iSource-1),EdgeM_I(iTarget-1))
        EdgeHigh=min(EdgeQ_I(iSource),  EdgeM_I(iTarget))
        if (EdgeHigh.gt.EdgeLow) then
           l=l+1
           iSourceMapE_IIC(l,m,i,j)=iSource
           iTargetMapE_IIC(l,m,i,j)=iTarget
           OverlapMapE_IIC(l,m,i,j)=EdgeHigh-EdgeLow
        endif
        if (EdgeQ_I(iSource).lt.EdgeM_I(iTarget)) then
           iSource=iSource+1
        else
           iTarget=iTarget+1
        endif
     enddo
     nOverlapMapE_IC(m,i,j)=l
  enddo

  end subroutine set_map_e_cell

!*****************************************************************************
!                           calc_q_edges
!  Calculate the edges of the Q2 cells for conservative remapping to M cells.
!*****************************************************************************
  subroutine calc_q_edges(E,n,E02,MperP2,Edge_I)
  implicit none

  integer,intent(in) :: n
  real,intent(in)    :: E(n), E02, MperP2 ! nodes, 2*rest energy [keV], M/p^2
  real,intent(out)   :: Edge_I(0:n)
  real :: EdgeE(0:n)
  integer :: k

  do k=1,n-1
     EdgeE(k)=sqrt(E(k)*E(k+1))
  enddo
  EdgeE(0)=E(1)*E(1)/EdgeE(1)
  EdgeE(n)=E(n)*E(n)/EdgeE(n-1)
  Edge_I(0:n)=sqrt((MperP2*EdgeE(0:n)*(EdgeE(0:n)+E02))**3)

  end subroutine calc_q_edges


!*****************************************************************************
!                           conservative_remap
!  First order conservative remapping of a quantity from one grid to another. 
!  Target quantity is obtained by the amount of overlap between the source and
!  target cells. Any particles outside the target grid are lost.
!*****************************************************************************
  subroutine conservative_remap(nSource,EdgeSource_I,ValueSource_I,nTarget,&
   EdgeTarget_I,ValueTarget_I)
  implicit none

  integer,intent(in) :: nSource,nTarget
  real,intent(in)    :: EdgeSource_I(0:nSource),ValueSource_I(nSource),&
                        EdgeTarget_I(0:nTarget)
  real,intent(out)   :: ValueTarget_I(nTarget)
  real :: EdgeLow,EdgeHigh   ! bounds of the overlap of the current two cells
  integer :: iSource,iTarget
  !--------------------------------------------------------------------------
  ValueTarget_I=0.
  iSource=1
  iTarget=1
  do while (iSource.le.nSource .and. iTarget.le.nTarget)
     EdgeLow=max(EdgeSource_I(iSource-1),EdgeTarget_I(iTarget-1))
     EdgeHigh=min(EdgeSource_I(iSource),  EdgeTarget_I(iTarget))
     if (EdgeHigh.gt.EdgeLow) ValueTarget_I(iTarget)=ValueTarget_I(iTarget) &
          +ValueSource_I(iSource)*(EdgeHigh-EdgeLow)
     ! advance whichever cell ends first
     if (EdgeSource_I(iSource).lt.EdgeTarget_I(iTarget)) then
        iSource=iSource+1
     else
        iTarget=iTarget+1
     endif
  enddo
  do iTarget=1,nTarget
     ValueTarget_I(iTarget)=ValueTarget_I(iTarget) &
          /(EdgeTarget_I(iTarget)-EdgeTarget_I(iTarget-1))
  enddo

  end subroutine conservative_remap


!*****************************************************************************
!                                 rk4    
!  Routine calculates y(t) integrating dy/dt and dt using Runge-Kutta 4th 
!   method
!  
!  y(t+dt) = y(t) + (k1 + 2*k2 + 2*k3 + k4) * dt/6
!  k1=dy/dt(t, y(t))
!  k2=dy/dt(t + 0.5*dt, y(t) + 0.5*dt*k1)
!  k3=dy/dt(t + 0.5*dt, y(t) + 0.5*dt*k2)
!  k4=dy/dt(t + dt, y(t) + dt*k3)
!*****************************************************************************
   subroutine rk4(y0,dt,y,t,dydt,ny,nt,y_out)
   implicit none
   integer,intent(in) :: ny,nt
   real,intent(in) :: y0,dydt(ny,nt),dt(nt),y(ny),t(nt)
   real,intent(out) :: y_out(:)
   integer i,i_1
   real y1,dt1,dt2,k1,k2,k3,k4

   y_out(1)=y0
   do i=2,nt
      i_1=i-1
      y1=y_out(i_1)
      dt1=dt(i_1)
      dt2=0.5*dt1
      call lintp2(y,t,dydt,ny,nt,y1,t(i_1),k1,'rk4')
      call lintp2(y,t,dydt,ny,nt,y1+dt2*k1,t(i_1)+dt2,k2,'rk4')
      call lintp2(y,t,dydt,ny,nt,y1+dt2*k2,t(i_1)+dt2,k3,'rk4')
      call lintp2(y,t,dydt,ny,nt,y1+dt1*k3,t(i_1)+dt1,k4,'rk4')
      y_out(i)=y1+dt1*(k1 + 2.*k2 + 2*k3 + k4)/6.
   enddo

   end subroutine rk4


!*****************************************************************************
!                        write_Q2info
!  Routine prints Q2 grid information.      
!   (1) constant Q1 in (a0,E), setting Q2=E
!   (2) constant Q2 in (a0,E), setting Q1=a0
!   (3) Daa, Dq2,q2
!*****************************************************************************
  subroutine write_Q2info(DEE,DaE,Daa0,DaE0,DEE0,&
                          Dqq1,Dqq2,&
                          Lshell,Ompe,keV,Pa,&
                          iL,ifpefce,iEnergy,iPa,iq,&
                          Eq,E,&
                          FileName1,FileName2,FileName3)
  implicit none

  integer,intent(in) :: iL,ifpefce,iEnergy,iPa,iq
  real,intent(in),dimension(iL,ifpefce,iEnergy,iPa) :: DEE,DaE
  real,intent(in),dimension(iL,ifpefce,0:iq+1,iPa) :: Daa0,DaE0,DEE0,E
  real,intent(in),dimension(iL,ifpefce,iq,iPa) :: Dqq1,Dqq2
  real,intent(in) :: Lshell(iL),keV(iEnergy),Eq(0:iq+1),Ompe(ifpefce),Pa(iPa)
  character(len=*),intent(in) :: FileName1,FileName2,FileName3
  real a(iEnergy),DaEEE(iEnergy,iPa),dE
  integer i,j,k,m

!!!! write Dqq
  open(unit=48,file=trim(FileName3))
  write(48,'(f7.0,f7.2)') 10000.,6.5 
  write(48,*) ifpefce,iq,iPa
  write(48,'(10f7.2)') Ompe
  write(48,'(8f12.5)') VarQ(1:iq)  
  do i=1,iL
      do j=1,ifpefce
        do k=1,iq
            write(48,'(f7.2,f12.5,a)') Ompe(j),VarQ(k),'   ! fpe/fce   E(keV)'
            write(48,*) 'alpha0    Daa/p^2     DQQ/Q^2  (sec^-1)'
            do m=1,iPa
            write(48,'(f5.1,1p2E18.5)') Pa(m),Dqq1(i,j,k,m),Dqq2(i,j,k,m)
            enddo
        enddo
    enddo
  enddo
  close(48)
  write(*,*) 'write Dq1q1, Dq2q2'
     
  open(unit=60,file=trim(FileName1))
  write(60,*) ifpefce,iEnergy,iPa
  write(60,'(1p10E11.3)') keV(:)
  do i=1,iL
    do j=1,ifpefce
        where (DEE(i,j,:,:).ne.0.) DaEEE(:,:)=DaE(i,j,:,:)/DEE(i,j,:,:)
        where (DEE(i,j,:,:).eq.0.) DaEEE(:,:)=0.
        do m=1,iPa
            a(1)=Pa(m)
            do k=2,iEnergy
            dE=(keV(k)-keV(k-1))
            a(k)=a(k-1)+0.5*(DaEEE(k,m)/keV(k)+DaEEE(k-1,m)/keV(k-1))*dE
            enddo
            write(60,'(1p10E12.4)') a(:)
        enddo
    enddo
  enddo
  close(60)
  open(unit=60,file=trim(FileName2))
  write(60,*) iL,ifpefce,iq,iPa
  write(60,'(1p10E11.3)') Eq(1:iq)
  do i=1,iL
      do j=1,ifpefce
        do k=1,iq
            write(60,'(1p10E12.4)') E(i,j,k,:)
        enddo
    enddo
  enddo
  close(60)

  end subroutine write_Q2info


! ************************************************************************
!                        calc_num_ptl          
!
! Subroutine calculates a value proportional to the number of particles
! ************************************************************************
  subroutine calc_num_ptl(f2,x,n)
  implicit none

  integer,intent(in) :: n
  real,intent(in) :: f2(n),x(n)
  real ptl
  integer i

  ptl=0.
  do i=2,n
     ptl=ptl+0.5*(f2(n)+f2(n-1))*(x(n)-x(n-1))
  enddo
  ptl=ptl+f2(1)*x(1)
  write(*,'(a,1pE11.3)') '# particle =',ptl

  end subroutine calc_num_ptl
!
!\
! Below subroutines are copied from CIMI standalone
!/  
!-----------------------------------------------------------------------
  subroutine lintp(xx,yy,n,x,y,NameCaller)
!-----------------------------------------------------------------------
!  Routine does 1-D interpolation.  xx must be increasing or decreasing
!  monotonically. 
   implicit none

   integer,intent(in) :: n
   real,intent(in) :: xx(:),yy(:),x
   character(len=*),intent(in) :: NameCaller
   real,intent(out) :: y
   integer i,jl,ju,jm,j
   real d,x1,minxx,maxxx  

!  Make sure xx is increasing or decreasing monotonically
  do i=2,n
     if (xx(n).gt.xx(1).and.xx(i).lt.xx(i-1)) then
        write(*,*) ' lintp: xx is not increasing monotonically '
        write(*,*) n,(xx(j),j=1,n)
        call CON_stop('IM: CIMI dies in DiagDiff lintp called from'//&
                      NameCaller)
      endif
     if (xx(n).lt.xx(1).and.xx(i).gt.xx(i-1)) then
        write(*,*) ' lintp: xx is not decreasing monotonically '
        write(*,*) n,(xx(j),j=1,n)
        call CON_stop('IM: CIMI dies in DiagDiff lintp called from'//&
                      NameCaller)
      endif
  enddo

!   Make sure x is inside xx range
    minxx=minval(xx)
    maxxx=maxval(xx)
    if (x <= minxx .or. x >= maxxx) then
       if ((xx(n) > xx(1)) .eqv. (x >= maxxx)) then
          y = yy(n)
       else
          y = yy(1)
       end if
       RETURN
    end if
    x1=x
    if (x1.lt.minxx)then
        x1=minxx
    endif
    if (x1.gt.maxxx)then
        x1=maxxx
    endif


! initialize lower and upper values
!
  jl=1
  ju=n
!
! if not dne compute a midpoint
!
10 if(ju-jl.gt.1)then
     jm=(ju+jl)/2
!
!    now replace lower or upper limit
!
     if((xx(n).gt.xx(1)).eqv.(x1.gt.xx(jm)))then
       jl=jm
     else
       ju=jm
     endif
!
!    try again
!
      go to 10
   endif
!
!    this is j
!
   j=jl      ! if x.le.xx(1) then j=1
!              if x.gt.xx(j).and.x.le.xx(j+1) then j=j
!              if x.gt.xx(n) then j=n-1
   d=xx(j+1)-xx(j)
   y=0.5*(yy(j)+yy(j+1))
   if(d.ne.0) y=(yy(j)*(xx(j+1)-x1)+yy(j+1)*(x1-xx(j)))/d

   end subroutine lintp


!-----------------------------------------------------------------------
  subroutine check_increasing(xx,n,NameCaller)
!-----------------------------------------------------------------------
!  Call CON_stop if xx is not increasing monotonically. 
   implicit none

   integer,intent(in) :: n
   real,intent(in) :: xx(n)
   character(len=*),intent(in) :: NameCaller
   integer i
   logical IsBad

   IsBad=.false.
   do i=2,n
      IsBad=IsBad.or.(xx(i).lt.xx(i-1))
   enddo
   if (IsBad) then
      write(*,*) ' check_increasing: xx is not increasing monotonically '
      write(*,*) n,xx
      call CON_stop('IM: CIMI dies in DiagDiff check_increasing called '//&
                    'from '//NameCaller)
   endif

   end subroutine check_increasing


!-------------------------------------------------------------------------------
   subroutine lintp2(x,y,v,nx,ny,x1,y1,v1,NameCaller)
!-------------------------------------------------------------------------------
!  Routine does 2-D interpolation.  x and y must be increasing or decreasing
!  monotonically
   implicit none
 
   integer,intent(in) :: nx,ny
   real,intent(in) :: x(nx),y(ny),v(nx,ny),x1,y1
   character(len=*),intent(in) :: NameCaller
   real,intent(out) :: v1
 
   real a,b,q00,q01,q10,q11
   integer i,i1,j1,j

   call locate1(x,nx,x1,i,NameCaller//'and lintp2')
   if (i.gt.(nx-1)) i=nx-1      ! extrapolation if out of range
   if (i.lt.1) i=1              ! extrapolation if out of range
   i1=i+1
   a=(x1-x(i))/(x(i1)-x(i))

   call locate1(y,ny,y1,j,NameCaller//'and lintp2')
   if (j.gt.(ny-1)) j=ny-1      ! extrapolation if out of range
   if (j.lt.1) j=1              ! extrapolation if out of range
   j1=j+1
   b=(y1-y(j))/(y(j1)-y(j))

   q00=(1.-a)*(1.-b)
   q01=(1.-a)*b
   q10=a*(1.-b)
   q11=a*b
   v1=q00*v(i,j)+q01*v(i,j1)+q10*v(i1,j)+q11*v(i1,j1)

   end subroutine lintp2

!--------------------------------------------------------------------------
   subroutine locate1(xx,n,x,j,NameCaller)
!--------------------------------------------------------------------------
!  Routine return a value of j such that x is between xx(j) and xx(j+1).
!  xx must be increasing or decreasing monotonically. If not, the locate will
!  stop at the turning point.
!  If xx is increasing:
!     If x=xx(m), j=m-1 so if x=xx(1), j=0  and if x=xx(n), j=n-1
!     If x < xx(1), j=0  and if x > xx(n), j=n
!  If xx is decreasing:
!     If x=xx(m), j=m so if x=xx(1), j=1  and if x=xx(n), j=n
!     If x > xx(1), j=0  and if x < xx(n), j=n
   implicit none

   integer,intent(in) :: n
   real,intent(in) :: xx(:),x
   character(len=*),intent(in) :: NameCaller
   integer,intent(out) :: j

   integer nn,i,jl,ju,jm

!  Make sure xx is increasing or decreasing monotonically
   nn=n
   monoCheck: do i=2,n
      if (xx(n).gt.xx(1).and.xx(i).lt.xx(i-1)) then
         nn=i-1
         exit monoCheck
      endif
      if (xx(n).lt.xx(1).and.xx(i).gt.xx(i-1)) then
         nn=i-1
         exit monoCheck
      endif
   enddo monoCheck
   if (nn.ne.n) then
      write(*,*)'locate1: xx is not increasing or decreasing monotonically'
      call CON_stop('IM: CIMI dies in DiagDiff locate1 called from'//&
                    NameCaller)
   endif

   jl=0
   ju=nn+1
10 if(ju-jl.gt.1)then
     jm=(ju+jl)/2
     if((xx(nn).gt.xx(1)).eqv.(x.gt.xx(jm)))then
       jl=jm
     else
       ju=jm
     endif
   go to 10
   endif
   j=jl

   end subroutine locate1

!\
! Spline interpolation subroutine from open source
!/
   subroutine spline (x, y, b, c, d, n, NameCaller)
!======================================================================
!  Calculate the coefficients b(i), c(i), and d(i), i=1,2,...,n
!  for cubic spline interpolation
!  s(x) = y(i) + b(i)*(x-x(i)) + c(i)*(x-x(i))**2 + d(i)*(x-x(i))**3
!  for  x(i) <= x <= x(i+1)
!  Alex G: January 2010
!----------------------------------------------------------------------
!  input..
!  x = the arrays of data abscissas (in strictly increasing order)
!  y = the arrays of data ordinates
!  n = size of the arrays xi() and yi() (n>=2)
!  output..
!  b, c, d  = arrays of spline coefficients
!  comments ...
!  spline.f90 program is based on fortran version of program spline.f
!  the accompanying function fspline can be used for interpolation
!======================================================================
implicit none
integer,intent(in) :: n
real,intent(in) :: x(n), y(n)
character(len=*),intent(in) :: NameCaller
real,intent(out) :: b(n), c(n), d(n)
integer i, j, gap
real h

gap = n-1
! check input
if (n.le.2) then
   write(*,*) ' In subroutine spline n < 2'
   call CON_stop('IM: CIMI dies in DiagDiff spline called from'//&
                 NameCaller)
endif
if (n.le.3) then
  b(1) = (y(2)-y(1))/(x(2)-x(1))   ! linear interpolation
  c(1) = 0.
  d(1) = 0.
  b(2) = b(1)
  c(2) = 0.
  d(2) = 0.
  return
end if
!
! step 1: preparation
!
d(1) = x(2) - x(1)
c(2) = (y(2) - y(1))/d(1)
do i = 2, gap
  d(i) = x(i+1) - x(i)
  b(i) = 2.*(d(i-1) + d(i))
  c(i+1) = (y(i+1) - y(i))/d(i)
  c(i) = c(i+1) - c(i)
end do
!
! step 2: end conditions 
!
b(1) = -d(1)
b(n) = -d(n-1)
c(1) = 0.
c(n) = 0.
if(n.ne.3) then
  c(1) = c(3)/(x(4)-x(2)) - c(2)/(x(3)-x(1))
  c(n) = c(n-1)/(x(n)-x(n-2)) - c(n-2)/(x(n-1)-x(n-3))
  c(1) = c(1)*d(1)**2/(x(4)-x(1))
  c(n) = -c(n)*d(n-1)**2/(x(n)-x(n-3))
end if
!
! step 3: forward elimination 
!
do i = 2, n
  h = d(i-1)/b(i-1)
  b(i) = b(i) - h*d(i-1)
  c(i) = c(i) - h*c(i-1)
end do
!
! step 4: back substitution
!
c(n) = c(n)/b(n)
do j = 1, gap
  i = n-j
  c(i) = (c(i) - d(i)*c(i+1))/b(i)
end do
!
! step 5: compute spline coefficients
!
b(n) = (y(n) - y(gap))/d(gap) + d(gap)*(c(gap) + 2.0*c(n))
do i = 1, gap
  b(i) = (y(i+1) - y(i))/d(i) - d(i)*(c(i+1) + 2.0*c(i))
  d(i) = (c(i+1) - c(i))/d(i)
  c(i) = 3.*c(i)
end do
c(n) = 3.0*c(n)
d(n) = d(n-1)

end subroutine spline


!*****************************************************************************
!                        init_PSD_for_diff_test
! 
!  Routine initializes PSD for diffusion routine test based on
!   analytical solution.
!*****************************************************************************
  subroutine init_PSD_for_diff_test(iChorMltLoc,iHissMltLoc,D0,xjac)
  use ModNumConst, ONLY: cPi
  use ModConst, ONLY: cLightSpeed, cElectronCharge
  use ModCimiPlanet, ONLY: nspec, amu_I, NameSpeciesExtension_I
  use ModCimiGrid, ONLY: nm
  use ModCimi, ONLY: f2, MinLonPar, MaxLonPar
  use ModCimiTrace, ONLY: sinA
  
  implicit none 

  integer,intent(in) :: iChorMltLoc,&  ! MLT index for chorus wave test
                        iHissMltLoc    !   "       "   hiss wave test
  real,intent(in) :: D0,xjac(ir,nm,nspec)
  integer m,&  ! varK index
          n,i,j,k,nel,&
          iChorLatLoc,&
          iHissLatLoc
  real :: c1 = 1.38, &
          c2 = 0.32, &
          c3,c4,&
          sinAc,sinAh,&
          Emin,Emax,E1,Xmin,Xmax,X1,DEE0,&
          E0                     ! electron rest energy in keV

  nel=0
  do n=1,nspec
     if (NameSpeciesExtension_I(n).eq.'_e') nel=n
  enddo
  E0=1.673e-27*amu_I(nel)*cLightSpeed*cLightSpeed &
                       /1000./cElectronCharge

  call test_plasmasphere 
  call find_loc_plasmapause

  iChorLatLoc=iLpp(iChorMltLoc)+4
  iHissLatLoc=iLpp(iHissMltLoc)-4
  write(*,*) 'Chorus Lat, MLT =',iChorLatLoc,iChorMltLoc
  write(*,*) 'Hiss Lat, MLT ='  ,iHissLatLoc,iHissMltLoc

  if (UsePitchAngleDiffusionTest) then
     if (.not.allocated(PSD_CHTest)) &
        allocate(PSD_CHTest(ik))
     if (.not.allocated(PSD_HITest)) &
        allocate(PSD_HITest(ik))
     ! initial analytic solution
     !!c3 = 0.5*cPi/(c1-22./15.*c2)
     c3 = 0.549048316*cPi
     c4 = c3*c3
     do m=1,ik 
        sinAc=sinA(iChorLatLoc,iChorMltLoc,m)
        sinAh=sinA(iHissLatLoc,iHissMltLoc,m)

        PSD_CHTest(m)=sin(c3*(c1*sinAc**2 &
                      - 0.666666667*c2*sinAc**3 &
                      - 0.8        *c2*sinAc**2.5))
        PSD_HITest(m)=sin(c3*(c1*sinAh**2 &
                      - 0.666666667*c2*sinAh**3 &
                      - 0.8        *c2*sinAh**2.5))
     enddo
     cLambda2D=c4*D0
     ! set PSD_Q
     do j=MinLonPar,MaxLonPar
        do m=1,ik
           do i=1,iLpp(j)
              PSD_Q(i,j,:,m)=PSD_HITest(m)
           enddo
           do i=iLpp(j)+1,ir
              PSD_Q(i,j,:,m)=PSD_CHTest(m)
           enddo
        enddo
     enddo
     ! set f2
     do n=1,nspec
        do m=1,ik
           do k=1,nm
              do j=MinLonPar,MaxLonPar
                 do i=1,iLpp(j)
                    f2(i,j,k,m,n)=xjac(i,k,n)*PSD_HITest(m)
                 enddo
                 do i=iLpp(j)+1,ir
                    f2(i,j,k,m,n)=xjac(i,k,n)*PSD_CHTest(m)
                 enddo
              enddo
           enddo
        enddo
     enddo
  endif

  if (UseEnergyDiffusionTest) then
     if (.not.allocated(PSD_CHTest)) &
        allocate(PSD_CHTest(iq))
     if (.not.allocated(PSD_HITest)) &
        allocate(PSD_HITest(iq))
     DEE0=D0*1.e7
     Emin=VarQ(1)/E0
     Emax=VarQ(iq)/E0
     Xmin=(Emin*(Emin+2.))**1.5/3.
     Xmax=(Emax*(Emax+2.))**1.5/3.
     c3 = 0.5*cPi/(Xmax-Xmin)
     c4 = c3*c3
     cLambda2D=c4*DEE0
     do k=1,iq
        E1=VarQ(k)/E0
        X1=(E1*(E1+2.))**1.5/3.
        PSD_CHTest(k)=cos(c3*(X1-Xmin))
        PSD_HITest(k)=PSD_CHTest(k)
        PSD_Q(:,:,k,:)=PSD_CHTest(k)
     enddo 
  endif

  end subroutine init_PSD_for_diff_test


!*****************************************************************************
!                        calc_Dcoef_for_diff_test
! 
!  This subroutine calculates Daa and overwrites chorus and hiss wave power
!   analytical solution.
!*****************************************************************************
  subroutine calc_Dcoef_for_diff_test(iChorMltLoc,iHissMltLoc,D0)
  use ModNumConst,    ONLY: cDegToRad
  use ModConst, ONLY: cLightSpeed, cElectronCharge
  use ModCimiPlanet, ONLY: nspec, amu_I, NameSpeciesExtension_I
  use CIMI_waves, ONLY: cDaa,cDaE,cDEE,&
                         hDaa,hDaE,hDEE,&
                         CHpower,HIpower,&
                         Cpower0,Hpower0,BLc0,BLh0
  
  use ModCimiTrace, ONLY: bo,sinA,tya
  implicit none

  integer,intent(in) :: iChorMltLoc,iHissMltLoc
  real,intent(in) :: D0

  integer m,&  ! varK index
          k,&  ! varQ index
          n,nel
  integer iChorLatLoc  ,&
          iHissLatLoc
  real :: c1 = 1.38, &
          c2 = 0.32, &
          E0                    ! electron rest energy in keV
  real y,sin2A,Daa0,Daa,cPo,hPo,&
       E1,DEE0,DEE,dXdE

  nel=0
  do n=1,nspec
     if (NameSpeciesExtension_I(n).eq.'_e') nel=n
  enddo
  E0=1.673e-27*amu_I(nel)*cLightSpeed*cLightSpeed &
                       /1000./cElectronCharge

  ! set all diff coef. and wave power zero
  Dqq1K(:,:,:,:)=0.
  Dqq2K(:,:,:,:)=0.
 
  ! set plasmasphere density and location 
  call test_plasmasphere  
  call find_loc_plasmapause

  ! set the area of interest for chorus and hiss    
  iChorLatLoc=iLpp(iChorMltLoc)+4
  iHissLatLoc=iLpp(iHissMltLoc)-4

  ! set Po=(BLc0/bo(i,j))*CHpower(i,j)/Cpower0=1 
  CHpower(:,:)=0.   ! except
  CHpower(iChorLatLoc,iChorMltLoc)=Cpower0 
  
  ! set Po=(BLh0/bo(i,j))*HIpower(i,j)/Hpower0=1 
  HIpower(:,:)=0.   ! except 
  HIpower(iHissLatLoc,iHissMltLoc)=Hpower0 
   

  cPo=(BLc0/bo(iChorLatLoc,iChorMltLoc))&
      *CHpower(iChorLatLoc,iChorMltLoc)/Cpower0
  hPo=(BLh0/bo(iHissLatLoc,iHissMltLoc))&
      *HIpower(iHissLatLoc,iHissMltLoc)/Hpower0
  if (UsePitchAngleDiffusionTest) then
     do m=0,ik+1
        ! chorus Daa
        y=sinA(iChorLatLoc,iChorMltLoc,m)
        sin2A=2.*y*sqrt(1.-y**2)
        Daa0=D0/((c1 - c2*(y+sqrt(y)))*sin2A)**2
        Daa=Daa0/cPo
        Dqq1K(iChorLatLoc,iChorMltLoc,:,m)=Daa
        ! hiss Daa
        y=sinA(iHissLatLoc,iHissMltLoc,m)
        sin2A=2.*y*sqrt(1.-y**2)
        Daa0=D0/((c1 - c2*(y+sqrt(y)))*sin2A)**2
        Daa=Daa0/hPo
        Dqq1K(iHissLatLoc,iHissMltLoc,:,m)=Daa
     enddo
  endif

  if (UseEnergyDiffusionTest) then
     DEE0=D0*1.e7
     do k=1,iq
        E1=VarQ(k)/E0
        dXdE=(E1+1.)*sqrt(E1*(E1+2.))
        DEE=DEE0/dXdE/dXdE/E1/E1       ! DEE/E^2
        Dqq2K(iChorLatLoc,iChorMltLoc,k,:)=DEE/cPo
        Dqq2K(iHissLatLoc,iHissMltLoc,k,:)=DEE/hPo
     enddo
  endif 

! recalculate tya to approximated solution in a dipole
  tya(:,:,:)=1.38 - 0.32 *(sinA(:,:,:) + sqrt(sinA(:,:,:)))

! const. Q2 curve
  do k=0,iq+1
     E_Q2c(:,:,k,:)=VarQ(k)
     E_Q2h(:,:,k,:)=VarQ(k)
  enddo

! dQ2/dE 
  dQ2dEK(:,:,:,:)=1. 
  call set_diag_diff_cache

  end subroutine calc_Dcoef_for_diff_test


!*****************************************************************************
!                        write_PSD_for_diff_test
! 
!  Routine initializes PSD for diffusion routine test based on
!   analytical solution.
!*****************************************************************************
  subroutine write_PSD_for_diff_test(Time,DtPSDTest,&
                                     iChorMltLoc,iHissMltLoc)
  use ModImTime, ONLY: TimeMax
  implicit none
  
  integer,intent(in) :: iChorMltLoc,iHissMltLoc
  real,intent(in) :: Time,&
                     DtPSDTest
  integer nstep         ,&
          iChorLatLoc   ,&
          iHissLatLoc

  nstep=int(TimeMax/DtPSDTest)+1

  ! set the area of interest for chorus and hiss    
  iChorLatLoc=iLpp(iChorMltLoc)+4
  iHissLatLoc=iLpp(iHissMltLoc)-4

  if (Time.eq.0.) then
     open(unit=60,file='IM/plots/PSD_chorus_test.dat')
     open(unit=62,file='IM/plots/PSD_hiss_test.dat')
     if (UsePitchAngleDiffusionTest) then
        write(60,*) nstep,ik
        write(62,*) nstep,ik
     endif
     if (UseEnergyDiffusionTest) then
        write(60,*) nstep,iq
        write(62,*) nstep,iq
     endif
  else   
     open(unit=60,file='IM/plots/PSD_chorus_test.dat',&
          status='old',position='append')
     open(unit=62,file='IM/plots/PSD_hiss_test.dat',&
          status='old',position='append')
  endif 
  if (UsePitchAngleDiffusionTest) then
     write(60,'(1p8E13.5)') PSD_CHTest(1:ik)/exp(cLambda2D*Time)
     write(60,'(1p8E13.5)') PSD_Q(iChorLatLoc,iChorMltLoc,1,1:ik) 
     write(62,'(1p8E13.5)') PSD_HITest(1:ik)/exp(cLambda2D*Time) 
     write(62,'(1p8E13.5)') PSD_Q(iHissLatLoc,iHissMltLoc,1,1:ik) 
  endif
  if (UseEnergyDiffusionTest) then
     write(60,'(1p9E13.5)') PSD_CHTest(1:iq)/exp(cLambda2D*Time)
     write(60,'(1p9E13.5)') PSD_Q(iChorLatLoc,iChorMltLoc,1:iq,1) 
     write(62,'(1p9E13.5)') PSD_HITest(1:iq)/exp(cLambda2D*Time) 
     write(62,'(1p9E13.5)') PSD_Q(iHissLatLoc,iHissMltLoc,1:iq,1) 
  endif
  close(60)
  close(62)

  end subroutine write_PSD_for_diff_test

  !=============================================================================
  !subroutine to fill plasmasphere for testing
  subroutine test_plasmasphere
    use ModCimiGrid,    ONLY: MinLonPar, MaxLonPar,ir=>np, ip=>nt
    use ModCimiTrace,   ONLY: ro, iba
    use ModPlasmasphere, ONLY:PlasDensity_C
    integer :: i,j
    !--------------------------------------------------------------------------
    allocate(PlasDensity_C(ir,ip))
    do j = MinLonPar, MaxLonPar
       do i = 1, iba(j)
          if (ro(i,j) <5.0) then
             PlasDensity_C(i,j) = 1000.0
          else
             PlasDensity_C(i,j) = 1.0
          endif
       end do
    end do
          
  end subroutine test_plasmasphere
  
  end module
