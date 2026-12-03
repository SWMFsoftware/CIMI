Module ModCimi
  use ModCimiGrid
  use ModCimiPlanet,ONLY: nspec
  use ModUtilities, ONLY: CON_Stop
  implicit none

  SAVE

  real    :: dt=1., dtmax=1. ! typical time step of cimi
  real    :: Time = 0.0
  logical :: UseStrongDiff = .false., UseDecay =.false.
  logical :: UseFLC=.false., useElectronDecay=.false.
  real    :: BetaLimiter = 1.5
  character(len=10) :: TypeLimiter = 'superbee'

  real    :: Pmin = 1e-6

  real    :: DecayTimescale = 36000. ! Seconds
  real, allocatable:: SDtime(:,:,:,:), f2(:,:,:,:,:)
  real, allocatable:: phot(:,:,:), Ppar_CI(:,:,:), &
       Pressure_CI(:,:,:), PressurePar_CI(:,:,:)
  real, allocatable:: FAC_C(:,:)
  real, allocatable:: Bmin_C(:,:)

  !Variable for E gain and loss
  real, allocatable :: driftin(:), driftout(:), &
       rbsumLocal(:), rbsumGlobal(:), rcsumLocal(:), rcsumGlobal(:)
  real, allocatable :: &
       eChangeOperator_CIIV(:,:,:,:,:), pChangeOperator_CIIV(:,:,:,:,:)
  real, allocatable :: eChangeLocal(:,:), eChangeGlobal(:,:)
  real, allocatable :: eTimeAccumult_CII(:,:,:,:), pTimeAccumult_CII(:,:,:,:)
  integer, allocatable :: iEnergyBin_CIIV(:,:,:,:,:)
  real, allocatable :: energy(:,:), Ebound(:,:), delE(:,:)
  real, allocatable :: &
       preF(:,:,:,:), preP(:,:,:,:), Eje1(:,:,:) ! precipitation output
  real, allocatable :: precipEnergyLoss(:,:,:,:), &
                       precipNumberLoss(:,:,:,:)
  integer, parameter :: &
       nOperator = 10, OpDrift_ = 1, OpBfield_ = 2, OpChargeEx_ = 3, &
       OpWaves_ = 4, OpStrongDiff_ = 5, OpDecay_ = 6, &
       OpLossCone_ = 7, OpFLC_ = 8, OpLossCone0_ = 9, OpFLC0_ = 10
! Note order and number of operators has been changed Waves are added
! and OpLossCone0_=9 is previous in time OpLossCone, same for OpFLC0_=10

! Variables brought over from Module BoundaryCheck in
! ModCimiBoundary. neng can now have a variable size making it
! necessary that these variables be allocatable.

  real, allocatable :: &
       vdr_q1(:,:,:), vdr_q3(:,:,:), vgyr_q1(:,:,:), vgyr_q3(:,:,:)
  real, allocatable :: &
       eng_q1(:,:,:), eng_q3(:,:,:), vexb(:,:,:), dif_q1(:,:,:)
  real, allocatable :: &
       Part_phot(:,:,:,:), dif_q3(:,:,:)

  ! Values brought over from cimi_run, need to be allocated to reduce
  ! stack size
  real, allocatable :: flux(:,:,:,:,:), psd(:,:,:,:,:), &
        vlEa(:,:,:,:,:), vpEa(:,:,:,:,:)
  real, allocatable :: achar(:,:,:,:,:)
  real, allocatable :: vl(:,:,:,:,:), vp(:,:,:,:,:), &
        fb(:,:,:,:)

  ! Global output array for proc 0 only
  real, allocatable :: FACGlobal_C(:,:), PressureGlobal_CI(:,:,:), PressureParGlobal_CI(:,:,:), &
    BminGlobal_C(:,:), photGlobal(:,:,:), PparGlobal_CI(:,:,:), DenGlobal_CI(:,:,:), &
    TempGlobal_CI(:,:,:), prePGlobal(:,:,:,:), preFGlobal(:,:,:,:), Eje1Global(:,:,:), &
    vdr_q3Global(:,:,:), eng_q3Global(:,:,:), part_photGlobal(:,:,:,:), vexbGlobal(:,:,:), dif_q3Global(:,:,:), &
    fluxGlobal(:,:,:,:,:), psdGlobal(:,:,:,:,:), vlEaGlobal(:,:,:,:,:), vpEaGlobal(:,:,:,:,:)

! in CIMI: eChangeOperator=xle(ns,ir,ip,je+2) Here we create one array
!   for all operators (plus one dimension)
!   eTimeAccumulatv=esum(ns,ir,ip,je+2) No need for additional
!   dimention because it's total energy

  logical :: IsStandAlone = .false.
  logical :: DoCalcPrecip = .true.
  logical :: IsStrictDrift = .false.
  real :: DtCalcPrecip = 10.
contains

  subroutine init_mod_cimi

    if(allocated(f2)) RETURN

    if (iProc < mod(nt,nProc))then
      nLonPar=(nt+nProc-1)/nProc
    else
      ! nLonPar is the number of points per proccess
      nLonPar=nt/nProc
    endif
    if(nLonPar < nGhostCell) then
      call CON_stop('Error: nLonPar<nGhostCell, increase nt or decrease nProc')
    endif
    MinLon = -nGhostCell+1
    MaxLon = nLonPar+nGhostCell
    nTotalCell = MaxLon - MinLon

    allocate(                         &
         phi(MinLon:MaxLon), xmlt(MinLon:MaxLon), &
         f2(np,MinLon:MaxLon,nm,nk,nspec),     &
         SDtime(np,MinLon:MaxLon,nm,nk),         &
         phot(np,MinLon:MaxLon,nspec),           &
         Ppar_CI(np,MinLon:MaxLon,nspec),        &
         Pressure_CI(np,MinLon:MaxLon,nspec),    &
         PressurePar_CI(np,MinLon:MaxLon,nspec), &
         FAC_C(np,MinLon:MaxLon),                &
         Bmin_C(np,MinLon:MaxLon),              &
         d4Element_C(np,nm,nk,nspec))
    ! minimum B field along each field line
    ! passed from GM to IM, now as an output of IM

    ! now allocate arrays for energy tracking
    allocate(eChangeOperator_CIIV(np,MinLon:MaxLon,neng+2,nOperator,nspec), &
         driftin(nspec), driftout(nspec), &
         rbsumLocal(nspec),rbsumGlobal(nspec), &
         rcsumLocal(nspec),rcsumGlobal(nspec))

    allocate(pChangeOperator_CIIV(np,MinLon:MaxLon,neng+2,nOperator,nspec), &
         eChangeLocal(nOperator,nspec),eChangeGlobal(nOperator,nspec), &
         eTimeAccumult_CII(np,minLon:maxLon,neng+2,nspec), &
         pTimeAccumult_CII(np,minLon:maxLon,neng+2,nspec))
    eChangeOperator_CIIV = 0.0; pChangeOperator_CIIV = 0.0
    eTimeAccumult_CII = 0.0; pTimeAccumult_CII = 0.0

    allocate(preP(np,MinLon:MaxLon,neng+2,nspec), preF(np,MinLon:MaxLon,neng+2,nspec), &
         Eje1(np,MinLon:MaxLon,nspec), precipEnergyLoss(np,MinLon:MaxLon,neng+2,nspec), &
         precipNumberLoss(np,MinLon:MaxLon,neng+2,nspec))
    preP = 0.0
    preF = 0.0
    Eje1 = 0.0
    precipEnergyLoss = 0.0
    precipNumberLoss = 0.0
    allocate(flux(np,MinLon:MaxLon,neng,npit,nspec), psd(np,MinLon:MaxLon,nm,nk,nspec), &
        vlEa(np,MinLon:MaxLon,neng,npit,nspec), vpEa(np,MinLon:MaxLon,neng,npit,nspec))
    allocate(vl(0:np,MinLon:MaxLon,nm,nk,nspec), vp(0:np,MinLon:MaxLon,nm,nk,nspec), &
        fb(MinLon:MaxLon,nm,nk,nspec), achar(0:np,MinLon:MaxLon,nm,nk,nspec))
    vl = 0.0
    vp = 0.0

    allocate(energy(neng,nspec), Ebound(neng,nspec), delE(neng,nspec))

    allocate( vdr_q1( np, MinLon:MaxLon, nspec ), vdr_q3( np, MinLon:MaxLon, nspec ), &
         vgyr_q1( np, MinLon:MaxLon, nspec ), vgyr_q3( np, MinLon:MaxLon, nspec ) )
    allocate( eng_q1( np, MinLon:MaxLon, nspec ), eng_q3( np, MinLon:MaxLon, nspec ), &
         vexb( np, MinLon:MaxLon, nspec ), dif_q1( np, MinLon:MaxLon, nspec ) )
    allocate( Part_phot( np, MinLon:MaxLon, neng, nspec ), dif_q3( np, MinLon:MaxLon, nspec ) )
    
    if(iProc == 0) then
      allocate( FACGlobal_C(np,nt), PressureGlobal_CI(np,nt,nspec), &
           PressureParGlobal_CI(np,nt,nspec), TempGlobal_CI(np,nt,nspec), &
           BminGlobal_C(np,nt), photGlobal(np,nt,nspec), PparGlobal_CI(np,nt,nspec), DenGlobal_CI(np,nt,nspec), &
           prePGlobal(np,nt,neng+2,nspec), preFGlobal(np,nt,neng+2,nspec), Eje1Global(np,nt,nspec), &
           vdr_q3Global(np,nt,nspec), eng_q3Global(np,nt,nspec), part_photGlobal(np,nt,neng,nspec), &
           vexbGlobal(np,nt,nspec), dif_q3Global(np,nt,nspec), &
           fluxGlobal(np,nt,neng,npit,nspec), psdGlobal(np,nt,nm,nk,nspec), &
           vlEaGlobal(np,nt,neng,npit,nspec), vpEaGlobal(np,nt,neng,npit,nspec))
      FACGlobal_C = 0.0; PressureGlobal_CI = 0.0; PressureParGlobal_CI = 0.0
      TempGlobal_CI = 0.0; BminGlobal_C = 0.0; photGlobal = 0.0
      PparGlobal_CI = 0.0; DenGlobal_CI = 0.0
      prePGlobal = 0.0; preFGlobal = 0.0; Eje1Global = 0.0
      vdr_q3Global = 0.0; eng_q3Global = 0.0; part_photGlobal = 0.0
      vexbGlobal = 0.0; dif_q3Global = 0.0
      fluxGlobal = 0.0; psdGlobal = 0.0; vlEaGlobal = 0.0; vpEaGlobal = 0.0
    endif

  end subroutine init_mod_cimi

end Module ModCimi
