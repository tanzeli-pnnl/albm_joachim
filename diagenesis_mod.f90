module diagenesis_mod
!---------------------------------------------------------------------------------
! Purpose: this module governs the diagenetic reactions of organic carbon in the 
!          sediments, which converts organic carbon to either CO2 and CH4.
!
!          [Stepanenko et al., 2011; Izvestiya, Atmospheric and 
!           Oceanic Physics], [Kessler et al., 2012; JGR] and [Hanson et al.,
!           2011; PLus One].
!
!---------------------------------------------------------------------------------
   use shr_ctrl_mod, inft => INFINITESIMAL_E8
   use shr_typedef_mod,       only : RungeKuttaCache3D
   use shr_param_mod
   use phy_utilities_mod
   use bg_utilities_mod
   use data_buffer_mod

   implicit none
   private
   public :: InitializeDiagenesisModule, DestructDiagenesisModule
   public :: DiagenesisModuleSetup, DiagenesisModuleCallback 
   public :: DiagenesisEquation, GetSedCLossRate 
   public :: ConstructActCarbonPool
   public :: mem_ch4
   ! memory cache for Runge-Kutta
   type(RungeKuttaCache3D) :: mem_ch4
   ! CH4 anaerobic production rates (umol C m-3 s-1)
   real(r8), allocatable :: rPCH4(:,:,:)
   ! CO2 anaerobic production rates (umol C m-3 s-1)
   real(r8), allocatable :: rnPCO2(:,:,:)
   ! CO2 aerobic production rates (umol C m-3 s-1)
   real(r8), allocatable :: rPCO2(:,:,:)
   ! pore-water substance dynamcis (umol/m3/s)
   real(r8), allocatable :: rDYN(:,:,:)
   ! gas ebullition rates in the sediments
   real(r8), allocatable :: Ebch4(:,:,:)
   ! lagged ice percentage
   real(r8), allocatable :: lagged_ice(:,:)
   ! diffusivity in the sediments (m2/s)
   real(r8), allocatable :: Dch4(:,:)
   ! passive pool mobilization rate (umol/m3/s)
   real(r8), allocatable :: pas2actC(:)

contains
   subroutine InitializeDiagenesisModule()
      implicit none

      allocate(rDYN(NSSUB,NCOL,NSLAYER+1))
      allocate(rPCH4(NPOOL,NCOL,NSLAYER+1))
      allocate(rPCO2(NPOOL,NCOL,NSLAYER+1))
      allocate(rnPCO2(NPOOL,NCOL,NSLAYER+1))
      allocate(Ebch4(NSSUB,NCOL,NSLAYER+1))
      allocate(lagged_ice(NCOL,NSLAYER+1))
      allocate(Dch4(NCOL,NSLAYER+1))
      allocate(pas2actC(NCOL))
      allocate(mem_ch4%K1(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%K2(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%K3(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%K4(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%K5(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%K6(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%nxt4th(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%nxt5th(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%interim(NSSUB,NCOL,NSLAYER+1))
      allocate(mem_ch4%rerr(NSSUB,NCOL,NSLAYER+1))

      call InitializeDiagenesisStateVariables()
      Ebch4 = 0.0_r8
      rDYN = 0.0_r8
      rPCH4 = 0.0_r8
      rPCO2 = 0.0_r8
      rnPCO2 = 0.0_r8
      Dch4 = 0.0_r8
      pas2actC = 0.0_r8
   end subroutine

   subroutine DestructDiagenesisModule()
      implicit none

      deallocate(rDYN)
      deallocate(rPCH4)
      deallocate(rPCO2)
      deallocate(rnPCO2)
      deallocate(Ebch4)
      deallocate(lagged_ice)
      deallocate(Dch4)
      deallocate(pas2actC)
      deallocate(mem_ch4%K1)
      deallocate(mem_ch4%K2)
      deallocate(mem_ch4%K3)
      deallocate(mem_ch4%K4)
      deallocate(mem_ch4%K5)
      deallocate(mem_ch4%K6)
      deallocate(mem_ch4%nxt4th)
      deallocate(mem_ch4%nxt5th)
      deallocate(mem_ch4%interim)
      deallocate(mem_ch4%rerr)
   end subroutine
   
   subroutine DiagenesisModuleSetup()
      implicit none

      call CalcDiagenesisRates()
      call UpdateBubbleFlux()
      call UpdateSubDiffusivity() 
   end subroutine

   subroutine DiagenesisModuleCallback(dt)
      implicit none
      real(r8), intent(in) :: dt
      real(r8) :: Porosity

      Porosity = sa_params(Param_Por)
      lagged_ice = m_sedIce / Porosity
      call AdjustNegativeConcentration()
      ! Add wind- and thermo-karst eroded C to surface C pool
      ! units: umol/m3/s
      call UpdateActCarbonPool(dt, 0d0)
      call UpdatePasCarbonPool(dt, 0d0)
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Govern the production of methane bubbles
   !
   !------------------------------------------------------------------------------
   subroutine DiagenesisEquation(con, dcon)
      implicit none
      real(r8), intent(in) :: con(NSSUB,NCOL,NSLAYER+1)
      real(r8), intent(out) :: dcon(NSSUB,NCOL,NSLAYER+1)
      real(r8), dimension(NSSUB) :: qb, qt, dC1, dC2
      real(r8) :: a, b
      integer :: Top_Index, Bottom_Index
      integer :: ii, icol

      do icol = 1, NCOL, 1
         Top_Index = m_sedWaterTopIndex(icol)
         Bottom_Index = m_sedWaterBtmIndex(icol)
         if (Top_Index>Bottom_Index) then
            dcon(:,icol,:) = 0.0_r8
            return
         end if
         call GetTopBoundaryFlux(con(:,icol,1), icol, qt)
         qb = 0.0_r8
         do ii = 1, NSLAYER+1, 1
            if (ii==1) then
               a = 0.5*(Dch4(icol,ii) + Dch4(icol,ii+1))
               dC1 = (con(:,icol,ii+1) - con(:,icol,ii)) / (m_Zs(ii+1) - m_Zs(ii))
               dcon(:,icol,ii) = (a*dC1 - qt) / m_dZs(ii) + rDYN(:,icol,ii) - &
                     Ebch4(:,icol,ii)
            else if (ii==NSLAYER+1) then
               b = 0.5*(Dch4(icol,ii-1) + Dch4(icol,ii))
               dC2 = (con(:,icol,ii) - con(:,icol,ii-1)) / (m_Zs(ii) - m_Zs(ii-1))
               dcon(:,icol,ii) = (qb - b*dC2) / m_dZs(ii) + rDYN(:,icol,ii) - &
                     Ebch4(:,icol,ii)
            else
               a = 0.5*(Dch4(icol,ii) + Dch4(icol,ii+1))
               b = 0.5*(Dch4(icol,ii-1) + Dch4(icol,ii))
               dC1 = (con(:,icol,ii+1) - con(:,icol,ii)) / (m_Zs(ii+1) - m_Zs(ii))
               dC2 = (con(:,icol,ii) - con(:,icol,ii-1)) / (m_Zs(ii) - m_Zs(ii-1))
               dcon(:,icol,ii) = (a*dC1 - b*dC2) / m_dZs(ii) + rDYN(:,icol,ii) - &
                     Ebch4(:,icol,ii)
            end if
         end do
      end do
      where(con<=0 .and. dcon<0) dcon = 0.0_r8
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Adjust negative sediment gas concentration (project negative values 
   !          to zero) - "Non-negative solutions of ODEs" (Shampine, L., 2005).
   !
   !------------------------------------------------------------------------------
   subroutine AdjustNegativeConcentration()
      implicit none

      where (m_sedSubCon<0) m_sedSubCon = 0.0_r8
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Calculate substance prod/loss rates
   !
   !------------------------------------------------------------------------------
   subroutine CalcDiagenesisRates()
      implicit none
      real(r8) :: Prtot, Prnet, Hch4, Hn2
      real(r8) :: Hco2, Ho2, fn2, fo2, fch4
      real(r8) :: Porosity, Re, Ps, Psat, pH
      real(r8) :: pch4, pn2, temp, Do2, depth
      real(r8) :: pool(NPOOL)
      integer :: ii, icol, indx

      Re = sa_params(Param_Re)
      Porosity = sa_params(Param_Por)
      Ps = m_surfData%pressure
      pH = LKpH(lake_info%itype) 
      do icol = 1, NCOL, 1
         indx = COUNT(m_soilColInd<=icol)
         do ii = 1, NSLAYER+1, 1
            if (m_sedIce(icol,ii)>=Porosity) then
               rPCH4(:,icol,ii) = 0.0_r8
               rPCO2(:,icol,ii) = 0.0_r8
               rnPCO2(:,icol,ii) = 0.0_r8
               Ebch4(:,icol,ii) = 0.0_r8
            else
               ! carbon mineralization rates
               temp = m_sedTemp(icol,ii)
               Do2 = m_sedSubCon(Wo2,icol,ii)
               pool = m_unfrzCarbPool(:,icol,ii)
               call Methanogenesis(pool, temp, Do2, rPCH4(:,icol,ii), &
                     rnPCO2(:,icol,ii)) 
               call AerobicDegradation(pool, temp, Do2, rPCO2(:,icol,ii))
               ! ebullition rates (Eq. (A.1), Stepanenko et al.)
               depth = m_Zs(ii) + m_Zw(indx) 
               Hch4 = CalcHenrySolubility(Wch4, temp, pH)
               Hn2 = CalcHenrySolubility(Wn2, temp, pH)
               !Ho2 = CalcHenrySolubility(Wo2, temp, pH)
               !Hco2 = CalcHenrySolubility(Wco2, temp, pH)
               pch4 = m_sedSubCon(Wch4,icol,ii)/Hch4
               pn2 = m_sedSubCon(Wn2,icol,ii)/Hn2
               !po2 = m_sedSubCon(Wo2,icol,ii)/Ho2
               !pco2 = m_sedSubcon(Wco2,icol,ii)/Hco2
               !Prtot = pn2 + po2 + pch4 + pco2
               !Prnet = Prtot - Ae * Porosity * (Ps + Roul*G*depth)            
               Prtot = pn2 + pch4
               Psat = Ae * Porosity * (Ps + Roul*G*depth)
               Prnet = max(Prtot-Psat, 0.0_r8)
               fn2 = pn2 / (Prtot + inft)
               !fo2 = po2 / (Prtot + inft)
               fch4 = pch4 / (Prtot + inft)
               Ebch4(Wn2,icol,ii) = Re * fn2 * Prnet * Hn2
               Ebch4(Wo2,icol,ii) = 0.0_r8 !Re * fo2 * Prnet * Ho2
               Ebch4(Wch4,icol,ii) = Re * fch4 * Prnet * Hch4
               Ebch4(Wco2,icol,ii) = 0.0_r8 !Re * (1.0-fn2-fo2-fch4) * Prnet * Hco2
               Ebch4(Wsrp,icol,ii) = 0.0_r8
            end if
         end do
         rDYN(Wn2,icol,:) = 0.0_r8
         rDYN(Wo2,icol,:) = -sum(rPCO2(:,icol,:),1)
         rDYN(Wco2,icol,:) = sum(rPCO2(:,icol,:),1) + sum(rnPCO2(:,icol,:),1)
         rDYN(Wch4,icol,:) = sum(rPCH4(:,icol,:),1)
         rDYN(Wsrp,icol,:) = ( sum(rPCH4(:,icol,:),1) + sum(rPCO2(:,icol,:),1) + &
               sum(rnPCO2(:,icol,:),1) ) / YC2P_POM
      end do
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: get top boundary flux.
   !
   !------------------------------------------------------------------------------
   subroutine GetTopBoundaryFlux(con, icol, topsflux)
      implicit none
      real(r8), intent(in) :: con(NSSUB)        ! units: umol/m3
      integer, intent(in) :: icol               ! soil column index
      real(r8), intent(out) :: topsflux(NSSUB)  ! units: umol/m2/s
      integer :: ii, indx

      if (m_lakeWaterTopIndex>WATER_LAYER+1) then
         topsflux = 0.0_r8
      else
         ! top dissolved substance fluxes
         indx = COUNT(m_soilColInd<=icol)
         topsflux = m_Ktb(indx) * (con - m_waterSubCon(Wn2:Wsrp,indx)) / DeltaD
         do ii = Wn2, Wo2, 1
            topsflux(ii) = min(0.0, topsflux(ii))
         end do
         do ii = Wco2, Wsrp, 1
            topsflux(ii) = max(0.0, topsflux(ii))
         end do
      end if
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: update bubble flux rates from sediment top.
   !
   !------------------------------------------------------------------------------
   subroutine UpdateBubbleFlux()
      implicit none
      integer :: ii, icol

      if (m_lakeWaterTopIndex>WATER_LAYER+1) then
         m_btmbflux = 0.0_r8
      else
         do icol = 1, NCOL, 1
            do ii = 1, NGAS, 1
               m_btmbflux(ii,icol) = sum(Ebch4(ii,icol,:)*m_dZs)
            end do
         end do
      end if
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Calculate dissolved substance diffusivity in sediments
   !
   !------------------------------------------------------------------------------
   subroutine UpdateSubDiffusivity()
      implicit none
      real(r8) :: Porosity, diffst
      integer :: ii, icol

      Porosity = sa_params(Param_Por)
      do icol = 1, NCOL, 1
         do ii = 1, NSLAYER+1, 1
            if (m_sedIce(icol,ii)>=Porosity) then
               diffst = CalcGasDiffusivityInIce(Wch4, m_sedTemp(icol,ii))
               Dch4(icol,ii) = diffst*0.66*Porosity 
            else
               ! Eq. (8) in Walter et al. (2000) gives Dch4 at the magnitude
               ! of 1e-9 but Goto et al. (2017; Marine Geophysical Research) shows
               ! this value at the magnitude of 1e-7
               Dch4(icol,ii) = 2.0d-7*0.66*Porosity   ! [Eq. (8) in Walter 2000]
            end if
         end do
      end do
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Construct active and passive carbon pool profile in sediments.
   !          Active carbon pool: [West and plug, 2008 JGR]
   !          Passive carbon pool: [Stepanenko et al., 2011]
   !  
   !------------------------------------------------------------------------------
   subroutine ConstructActCarbonPool()
      implicit none
      real(r8) :: Ht, Zs, time, Ctotal
      real(r8) :: Ct, Rco
      integer  :: ii, itk, icol
      integer  :: margin, indx
      
      do icol = 1, NCOL, 1
         margin = icol
         if (lake_info%thrmkst/=2) then
            ! non-yedoma region
            m_frzCarbPool(actC,icol,:) = 0.0_r8
            m_unfrzCarbPool(actC,icol,:) = 0.0_r8
         else
            ! permafrost thawing rate (m/(yr^0.5))
            if (margin==1) then
               Ct = 0.67_r8
            else
               Ct = 0.77_r8
            end if
            Rco = 2.149145d-10 
            do itk = NSLAYER+1, 1, -1
               if (m_sedIce(icol,itk)<=0) then
                  exit
               end if
            end do
            if (itk==NSLAYER+1) then
               m_frzCarbPool(actC,icol,:) = 0.0_r8
               m_unfrzCarbPool(actC,icol,:) = 0.0_r8
            else
               Ht = m_Zs(itk)
               indx = COUNT(m_soilColInd<=icol)
               do ii = 1, NSLAYER+1, 1
                  Zs = m_Zs(ii)
                  if (Zs+m_Zw(indx)>25) then
                     m_frzCarbPool(actC,icol,ii:NSLAYER+1) = 0.0_r8
                     m_unfrzCarbPool(actC,icol,ii:NSLAYER+1) = 0.0_r8
                     exit
                  end if
                  if (ii<=itk) then
                     ! time that talik has developed
                     time = SECOND_OF_YEAR * (Ht**2 - Zs**2) / Ct**2
                     Ctotal = max(0.0_r8, oldcarb0*(1.0-Rco*time))
                  else
                     Ctotal = oldcarb0
                  end if
                  ! mean labile carbon density (umol/m3)
                  Ctotal = Ctotal / 3.0 / MasC * 1.0d+9
                  m_frzCarbPool(actC,icol,ii) = Ctotal * lagged_ice(icol,ii)
                  m_unfrzCarbPool(actC,icol,ii) = Ctotal - m_frzCarbPool(actC,icol,ii)
               end do
            end if
         end if
      end do
   end subroutine

   subroutine ConstructPasCarbonPool()
      implicit none
      real(r8), parameter :: soc_ref = 21.98_r8    ! catchment SOC of Quebec
      real(r8), parameter :: carb0 = 8.9386_r8     ! carbon constant
      real(r8) :: fsoc, fshape, fersn
      real(r8) :: labile, carbon, dampen 
      character(cx) :: strmsg
      integer :: icol, margin

      dampen = sa_params(Param_DMP)
      do icol = 1, NCOL, 1
         margin = icol
         ! surface soil organic carbon density
         fshape = ( sqrt(1.0d-6*lake_info%Asurf) / lake_info%depth )**(-0.555)
         fsoc = m_soc / soc_ref
         if (lake_info%thrmkst==2 .and. margin==1) then
            fersn = 1.0d0 / 2.0d0
            labile = 0.05
         else if (lake_info%thrmkst==1 .and. margin==1) then
            fersn = 1.0d0 / 6.0d0
            labile = 0.05
         else
            fersn = 0.0_r8
            labile = 0.05
         end if
         carbon = (labile*carb0*fshape*fsoc + m_soc*fersn)*1d9/MasC
         pas2actC(icol) = 4d-3*carb0*fshape*fsoc*1d9/MasC/SECOND_OF_YEAR
         if (dampen>0) then
            carbon = carbon * dampen / (1.0 - exp(-dampen))
            pas2actC(icol) = pas2actC(icol) * dampen / (1.0 - exp(-dampen))
            m_frzCarbPool(pasC,icol,:) = carbon * lagged_ice(icol,:) * exp(-dampen*m_Zs)
            m_unfrzCarbPool(pasC,icol,:) = carbon * (1.0 - lagged_ice(icol,:)) * &
                  exp(-dampen*m_Zs)
         else
            m_frzCarbPool(pasC,icol,:) = carbon * lagged_ice(icol,:)
            m_unfrzCarbPool(pasC,icol,:) = carbon * (1.0 - lagged_ice(icol,:))
         end if
      end do
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: update the active and passive carbon profile in sediments.
   !          Active carbon pool: [West and plug, 2008 JGR]
   !          Passive carbon pool: [Stepanenko et al., 2011]
   !  
   !------------------------------------------------------------------------------
   subroutine UpdateActCarbonPool(dt, rDOCer)
      implicit none
      real(r8), intent(in) :: dt       ! time interval (sec)
      real(r8), intent(in) :: rDOCer   ! DOC gain by erosion (umol/m3/s)
      real(r8) :: frice_lag, frice, ratio
      real(r8) :: Porosity, Ctotal, decay
      real(r8) :: cDOC
      integer  :: ii, icol

      Porosity = sa_params(Param_Por)
      do icol = 1, NCOL, 1
         if (lake_info%thrmkst/=2) then
            return   ! non-yedoma region
         end if
         ! Update C pool due to erosion and surface exchange
         m_unfrzCarbPool(actC,icol,1) = m_unfrzCarbPool(actC,icol,1) + &
               rDOCer*dt
         ! Shrink C pool due to degradation
         do ii = 1, NSLAYER+1, 1
            Ctotal = m_unfrzCarbPool(actC,icol,ii) + m_frzCarbPool(actC,icol,ii)
            if (Ctotal>e8) then
               decay = rPCH4(actC,icol,ii) + rnPCO2(actC,icol,ii) + rPCO2(actC,icol,ii)
               m_unfrzCarbPool(actC,icol,ii) = m_unfrzCarbPool(actC,icol,ii) - decay*dt
               m_unfrzCarbPool(actC,icol,ii) = max(0.0_r8, m_unfrzCarbPool(actC,icol,ii))
               ! redistribute frozen and unfrozen carbon pools
               frice = m_sedIce(icol,ii) / Porosity 
               frice_lag = lagged_ice(icol,ii)
               if (frice>frice_lag) then
                  ! ice expand and freezing carbon
                  ratio = (frice - frice_lag) / (1.0 - frice_lag)
                  m_frzCarbPool(actC,icol,ii) = m_frzCarbPool(actC,icol,ii) + &
                        ratio * m_unfrzCarbPool(actC,icol,ii)
                  m_unfrzCarbPool(actC,icol,ii) = m_unfrzCarbPool(actC,icol,ii) * &
                        (1.0 - ratio)
               else if (frice<frice_lag) then
                  ! ice shrink and thawing carbon
                  ratio = (frice_lag - frice) / frice_lag
                  m_unfrzCarbPool(actC,icol,ii) = m_unfrzCarbPool(actC,icol,ii) + &
                        ratio * m_frzCarbPool(actC,icol,ii)
                  m_frzCarbPool(actC,icol,ii) = m_frzCarbPool(actC,icol,ii) * &
                        (1.0 - ratio)
               end if
            else
               m_frzCarbPool(actC,icol,ii) = 0.0_r8
               m_unfrzCarbPool(actC,icol,ii) = 0.0_r8
            end if
         end do
      end do
   end subroutine

   subroutine UpdatePasCarbonPool(dt, rDOCer)
      implicit none
      real(r8), intent(in) :: dt       ! time step (sec)
      real(r8), intent(in) :: rDOCer   ! DOC gain by erosion (umol/m3/s)
      real(r8) :: Ctotal, Porosity
      real(r8) :: ratio, decay, dampen
      real(r8) :: frice_lag, frice
      integer :: ii, icol

      Porosity = sa_params(Param_Por)
      dampen = sa_params(Param_DMP)
      do icol = 1, NCOL, 1
         ! update C pool due to erosion
         m_unfrzCarbPool(pasC,icol,1) = m_unfrzCarbPool(pasC,icol,1) + rDOCer*dt
         ! aerobic and anaerobic mineralization and freeze/thaw
         do ii = 1, NSLAYER+1, 1
            Ctotal = m_unfrzCarbPool(pasC,icol,ii) + m_frzCarbPool(pasC,icol,ii)
            if (Ctotal>e8) then
               decay = rPCH4(pasC,icol,ii) + rnPCO2(pasC,icol,ii) + rPCO2(pasC,icol,ii) 
               m_unfrzCarbPool(pasC,icol,ii) = m_unfrzCarbPool(pasC,icol,ii) - &
                     decay*dt + pas2actC(icol)*exp(-dampen*m_Zs(ii))*dt
               m_unfrzCarbPool(pasC,icol,ii) = max(0.0_r8, m_unfrzCarbPool(pasC,icol,ii))
               ! redistribute frozen and unfrozen carbon pools
               frice = m_sedIce(icol,ii) / Porosity
               frice_lag = lagged_ice(icol,ii)
               if (frice>frice_lag) then
                  ! ice expand and freezing carbon
                  ratio = (frice - frice_lag) / (1.0 - frice_lag)
                  m_frzCarbPool(pasC,icol,ii) = m_frzCarbPool(pasC,icol,ii) + &
                        ratio * m_unfrzCarbPool(pasC,icol,ii)
                  m_unfrzCarbPool(pasC,icol,ii) = m_unfrzCarbPool(pasC,icol,ii) * &
                        (1.0 - ratio)
               else if (frice<frice_lag) then     
                  ! ice shrink and thawing carbon
                  ratio = (frice_lag - frice) / frice_lag
                  m_unfrzCarbPool(pasC,icol,ii) = m_unfrzCarbPool(pasC,icol,ii) + &
                        ratio * m_frzCarbPool(pasC,icol,ii)
                  m_frzCarbPool(pasC,icol,ii) = m_frzCarbPool(pasC,icol,ii) * &
                        (1.0 - ratio)
               end if
            else
               m_frzCarbPool(pasC,icol,ii) = 0.0_r8
               m_unfrzCarbPool(pasC,icol,ii) = 0.0_r8
            end if
         end do
      end do
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Calculate CH4/CO2 production rate.
   !
   !------------------------------------------------------------------------------
   subroutine GetSedCLossRate(pco2o, pco2n, pch4o, pch4n)
      implicit none
      real(r8), intent(out) :: pco2o   ! units: umol/m2/s
      real(r8), intent(out) :: pco2n   ! units: umol/m2/s
      real(r8), intent(out) :: pch4o   ! units: umol/m2/s
      real(r8), intent(out) :: pch4n   ! units: umol/m2/s
      integer :: icol, indx0, indx

      pco2o = 0._r8
      pco2n = 0._r8
      pch4o = 0._r8
      pch4n = 0._r8
      indx0 = 1
      do icol = 1, NCOL, 1
         indx = COUNT(m_soilColInd<=icol)
         pco2n = pco2n + sum( (rPCO2(pasC,icol,:)+rnPCO2(pasC,icol,:))*m_dZs ) * &
               sum(m_dAz(indx0:indx)) / m_Az(1)
         pco2o = pco2o + sum( (rPCO2(actC,icol,:)+rnPCO2(actC,icol,:))*m_dZs ) * &
               sum(m_dAz(indx0:indx)) / m_Az(1)
         pch4n = pch4n + sum( rPCH4(pasC,icol,:)*m_dZs ) * &
               sum(m_dAz(indx0:indx)) / m_Az(1)
         pch4o = pch4o + sum( rPCH4(actC,icol,:)*m_dZs ) * &
               sum(m_dAz(indx0:indx)) / m_Az(1)
         indx0 = indx
      end do
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Initialize sediment gas profiles
   !
   !------------------------------------------------------------------------------
   subroutine InitializeDiagenesisStateVariables()
      implicit none
      real(r8) :: ps, temp, Porosity, pH
      integer :: ii, icol

      pH = LKpH(lake_info%itype) 
      Porosity = sa_params(Param_Por)
      do icol = 1, NCOL, 1
         do ii = 1, NSLAYER+1, 1
            temp = m_sedTemp(icol,ii)
            ps = Xch4 * P0    ! CH4 
            m_sedSubCon(Wch4,icol,ii) = Porosity*CalcEQConc(Wch4,temp,pH,ps)
            ps = 1.0d-6 * m_radPars%qCO2 * P0   ! CO2
            m_sedSubCon(Wco2,icol,ii) = Porosity*CalcEQConc(Wco2,temp,pH,ps)
            m_sedSubCon(Wsrp,icol,ii) = (m_sedSubCon(Wco2,icol,ii) + &
                  m_sedSubCon(Wch4,icol,ii)) / YC2P_POM
            m_sedSubCon(Wn2,icol,ii) = 0.0_r8   ! initially no n2
            m_sedSubCon(Wo2,icol,ii) = 0.0_r8   ! initially no o2
         end do
      end do
      m_btmbflux = 0.0_r8

      ! initialize 14C-depleted and 14C-enrich carbon pool 
      lagged_ice = m_sedIce / Porosity
      call ConstructPasCarbonPool()
      call ConstructActCarbonPool()  
   end subroutine

end module diagenesis_mod
