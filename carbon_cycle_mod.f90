module carbon_cycle_mod
!---------------------------------------------------------------------------------
! Purpose: this module governs the concentration of water dissolved substances.
!          
!          References include Tang's thesis; Stepanenko et al., 2011;
!           and Hanson et al., 2004, 2011 & 2014.
!
!---------------------------------------------------------------------------------
   use shr_kind_mod,          only : r8
   use shr_ctrl_mod,          only : WATER_LAYER, NGAS, NWSUB, lake_info, &
                                     e8 => SHR_CTRL_E8
   use shr_typedef_mod,       only : RungeKuttaCache2D
   use shr_param_mod
   use phy_utilities_mod 
   use bg_utilities_mod
   use data_buffer_mod

   implicit none
   private
   public :: mem_sub, mem_poc, top_fluxes
   public :: InitializeCarbonModule, DestructCarbonModule
   public :: CarbonModuleSetup, CarbonModuleCallback 
   public :: CarbonCycleEquation, ParticulateEquation 
   public :: GetO2ProductionRate, GetCO2ProductionRate
   public :: GetpCO2MixingRatio
   ! memory cache for Runge-Kutta
   type(RungeKuttaCache2D) :: mem_sub
   type(RungeKuttaCache2D) :: mem_poc
   ! gas transfer velocity
   real(r8), allocatable :: Kg(:)
   ! top surface exchange (umol/m2/s)
   real(r8), allocatable :: top_fluxes(:)
   ! particulate settling velocity (m/s)
   real(r8), allocatable :: Vsettl(:,:)
   ! algae density (kg/m3)
   real(r8), allocatable :: RhoA(:,:)
   ! DOC photo degradation (umol/m3/s)
   real(r8), allocatable :: rCDOM(:)
   ! heterotrophic respiration (umol/m3/s)
   real(r8), allocatable :: rRDOC(:,:)
   ! carbon fixation rate (umol/m3/s)
   real(r8), allocatable :: rGPP(:,:)
   ! phytoplankton metabolic loss (umol/m3/s)
   real(r8), allocatable :: rLPOC(:,:)
   real(r8), allocatable :: rRLPOC(:,:)
   ! CH4 oxidation (umol/m3/s)
   real(r8), allocatable :: rOCH4(:)
   ! water substance dynamcis (umol/m3/s) 
   real(r8), allocatable :: rDYN(:,:)
   ! POC dynamics (umol/m3/s)
   real(r8), allocatable :: rPDYN(:,:)
   ! PAR radiation (mol/m2/s)
   real(r8), allocatable :: Ipar(:)
   ! Chla : C ratio (mg chla mmol C-1)
   real(r8), allocatable :: rChl2C(:,:)
   ! POC resuspension (umol/m3/s)
   real(r8), allocatable :: RsPOCLoad(:,:)
   ! DOCtr flocculation rate (umol/m3/s)
   real(r8), allocatable :: rfloc(:)
   ! DOC wetland and erosion loads
   real(r8), allocatable :: WtCLoad(:)
   ! DOC, DIC, P, DO and POC streamflow loads
   real(r8), allocatable :: SwDOCLoad(:)
   real(r8), allocatable :: SwDICLoad(:)
   real(r8), allocatable :: SwPOCLoad(:,:)
   real(r8), allocatable :: SwSRPLoad(:)
   real(r8), allocatable :: SwDOLoad(:)
   ! stream out flow rate (s-1)
   real(r8), allocatable :: SwQso(:)
   ! DOC Aerial and rainfall loads and P deposition
   real(r8) :: AeCLoad, RfCLoad
   real(r8) :: AePLoad

contains
   subroutine InitializeCarbonModule()
      implicit none

      allocate(Kg(NGAS))
      allocate(top_fluxes(NWSUB))
      allocate(RsPOCLoad(NPOC,WATER_LAYER+1))
      allocate(Vsettl(NPOC,WATER_LAYER+1))
      allocate(RhoA(NPOC,WATER_LAYER+1))
      allocate(rDYN(NWSUB,WATER_LAYER+1))
      allocate(rPDYN(NPOC,WATER_LAYER+1))
      allocate(rCDOM(WATER_LAYER+1))
      allocate(rGPP(NPOC,WATER_LAYER+1))
      allocate(rRDOC(NDOC,WATER_LAYER+1))
      allocate(rLPOC(NPOC,WATER_LAYER+1))
      allocate(rRLPOC(NPOC,WATER_LAYER+1))   
      allocate(rOCH4(WATER_LAYER+1))
      allocate(rfloc(WATER_LAYER+1))
      allocate(Ipar(WATER_LAYER+1))
      allocate(rChl2C(NPOC,WATER_LAYER+1))
      allocate(WtCLoad(WATER_LAYER+1))
      allocate(SwDOCLoad(WATER_LAYER+1))
      allocate(SwDICLoad(WATER_LAYER+1))
      allocate(SwPOCLoad(NPOC,WATER_LAYER+1))
      allocate(SwSRPLoad(WATER_LAYER+1))
      allocate(SwDOLoad(WATER_LAYER+1))
      allocate(SwQso(WATER_LAYER+1))
      allocate(mem_sub%K1(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%K2(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%K3(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%K4(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%K5(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%K6(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%nxt4th(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%nxt5th(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%interim(NWSUB,WATER_LAYER+1))
      allocate(mem_sub%rerr(NWSUB,WATER_LAYER+1))
      allocate(mem_poc%K1(NPOC,WATER_LAYER+1))
      allocate(mem_poc%K2(NPOC,WATER_LAYER+1))
      allocate(mem_poc%K3(NPOC,WATER_LAYER+1))
      allocate(mem_poc%K4(NPOC,WATER_LAYER+1))
      allocate(mem_poc%K5(NPOC,WATER_LAYER+1))
      allocate(mem_poc%K6(NPOC,WATER_LAYER+1))
      allocate(mem_poc%nxt4th(NPOC,WATER_LAYER+1))
      allocate(mem_poc%nxt5th(NPOC,WATER_LAYER+1))
      allocate(mem_poc%interim(NPOC,WATER_LAYER+1))
      allocate(mem_poc%rerr(NPOC,WATER_LAYER+1))

      call InitializeCarbonStateVariables()
      rCDOM = 0.0_r8
      rGPP = 0.0_r8
      rRDOC = 0.0_r8
      rLPOC = 0.0_r8
      rRLPOC = 0.0_r8
      rOCH4 = 0.0_r8
      rDYN = 0.0_r8
      rPDYN = 0.0_r8
      rfloc = 0.0_r8
      Kg = 0.0_r8
      top_fluxes = 0.0_r8
      Vsettl = 0.0_r8
      Ipar = 0.0_r8
      rChl2C = 0.24_r8 
      RsPOCLoad = 0.0_r8
      RhoA = Roul
      AeCLoad = 0.0_r8
      AePLoad = 0.0_r8
      WtCLoad = 0.0_r8
      RfCLoad = 0.0_r8
      SwDOCLoad = 0.0_r8
      SwDICLoad = 0.0_r8
      SwSRPLoad = 0.0_r8
      SwPOCLoad = 0.0_r8
      SwDOLoad = 0.0_r8
      SwQso = 0.0_r8
   end subroutine

   subroutine DestructCarbonModule()
      implicit none

      deallocate(Kg)
      deallocate(top_fluxes)
      deallocate(RsPOCLoad)
      deallocate(Vsettl)
      deallocate(RhoA)
      deallocate(rDYN)
      deallocate(rPDYN)
      deallocate(rCDOM)
      deallocate(rGPP)
      deallocate(rRDOC)
      deallocate(rLPOC)
      deallocate(rRLPOC)
      deallocate(rOCH4)
      deallocate(rfloc)
      deallocate(Ipar)
      deallocate(rChl2C)
      deallocate(WtCLoad)
      deallocate(SwDOCLoad)
      deallocate(SwDICLOad)
      deallocate(SwPOCLoad)
      deallocate(SwSRPLoad)
      deallocate(SwDOLoad)
      deallocate(SwQso)
      deallocate(mem_sub%K1)
      deallocate(mem_sub%K2)
      deallocate(mem_sub%K3)
      deallocate(mem_sub%K4)
      deallocate(mem_sub%K5)
      deallocate(mem_sub%K6)
      deallocate(mem_sub%nxt4th)
      deallocate(mem_sub%nxt5th)
      deallocate(mem_sub%interim)
      deallocate(mem_sub%rerr)
      deallocate(mem_poc%K1)
      deallocate(mem_poc%K2)
      deallocate(mem_poc%K3)
      deallocate(mem_poc%K4)
      deallocate(mem_poc%K5)
      deallocate(mem_poc%K6)
      deallocate(mem_poc%nxt4th)
      deallocate(mem_poc%nxt5th)
      deallocate(mem_poc%interim)
      deallocate(mem_poc%rerr)
   end subroutine

   subroutine CarbonModuleSetup(isHourNode)
      implicit none
      logical, intent(in) :: isHourNode
      real(r8) :: temp, w10, rho0, vv
      real(r8) :: k600SR, k600CC, k600UW
      real(r8) :: Schmidt, Cpas, Cact
      real(r8) :: Vsum 
      integer  :: ii, jj, icol
      integer  :: gas, top, indx, indx0

      top = 1
      temp = m_waterTemp(top)
      if (temp>=T0) then
         rho0 = m_wrho(top)
         vv = m_dVsc(top) / rho0
         !k600CC = CalcPistonVelocity(m_surfData%wind)
         !k600SR = CalcPistonVelocity(m_surfData%wind, temp, rho0, vv, &
         !   m_Heff, m_Hmix(1))
         k600UW = CalcPistonVelocity(lake_info, m_surfData%wind, temp, &
            rho0, m_Heff, m_Hmix(1))
         do gas = Wn2, Wch4, 1
            Schmidt = CalcSchmidtNumber(gas, temp)
            !Kg(gas) = k600SR / sqrt(Schmidt)
            !Kg(gas) = k600CC * (600.0/Schmidt)**0.5
            Kg(gas) = k600UW / sqrt(Schmidt)
         end do
      else
         Kg = 0.0_r8
      end if
      ! update hourly chemistry fluxes 
      if (isHourNode) then
         call DeriveSubLateralFlux()
      end if
      call CalcCarbonCycleRates(isHourNode)
      if (isHourNode) then
         ! add burial C to sediment C pool
         indx0 = 1
         do icol = 1, NCOL, 1
            indx = COUNT(m_soilColInd<=icol) 
            Cpas = 0.98 * sum(m_burialAlCarb(indx0:indx)*m_dAz(indx0:indx)) / &
                  sum(m_dAz(indx0:indx))
            Cact = 0.02 * sum(m_burialAlCarb(indx0:indx)*m_dAz(indx0:indx)) / & 
                  sum(m_dAz(indx0:indx)) + sum(m_burialAtCarb(indx0:indx)* &
                  m_dAz(indx0:indx)) / sum(m_dAz(indx0:indx))
            m_unfrzCarbPool(:,icol,1) = m_unfrzCarbPool(:,icol,1) + &
                  (/Cpas,Cact/) / m_dZs(1)
            indx0 = indx + 1
         end do
         m_burialAlCarb = 0.0_r8
         m_burialAtCarb = 0.0_r8
      end if
      call UpdatePOMSettlingVelocity()
      RsPOCLoad = 0.0_r8
      indx = m_lakeWaterTopIndex
      do jj = indx, WATER_LAYER+1, 1
         do ii = 1, NPOC, 1
            if (m_sinkPOCPool(ii,jj)>e8) then
               Vsum = sum(m_Az(indx:jj)*m_dZw(indx:jj))
               RsPOCLoad(ii,indx:jj) = RsPOCLoad(ii,indx:jj) + &
                     Scsed * m_dAz(jj) / Vsum 
            end if
         end do
      end do
      call CalcSurfaceExchange(m_waterSubCon(:,top), top_fluxes)
   end subroutine

   subroutine CarbonModuleCallback(isHourNode, hindx, dt)
      implicit none
      logical, intent(in) :: isHourNode
      integer(i8), intent(in) :: hindx
      real(r8), intent(in) :: dt
      real(r8) :: avgPOC(NPOC)
      real(r8) :: maxPOC, cDOC, tzw
      real(r8) :: fdpoc, rDPOC, rsPOC
      integer, save :: prv_top = 1
      integer :: top, bottom, ii, jj
 
      top = m_lakeWaterTopIndex
      bottom = WATER_LAYER + 1
      call AdjustNegativeConcentrations()
      call ConvectiveMixing()
      ! assuming no dissolved substances in ice layers
      ! coagulation precipitation
      do ii = 1, top-1, 1
         cDOC = sum( m_waterSubCon(Waqdoc:Wtrdoc,ii) )
         m_burialAlCarb(ii:bottom) = m_burialAlCarb(ii:bottom) + &
               cDOC * m_dZw(ii)
         m_waterSubCon(Waqdoc:Wtrdoc,ii) = 0.0_r8
         m_waterSubCon(Wo2,ii) = 0.0_r8
         m_waterSubCon(Wco2,ii) = 0.0_r8
         m_waterSubCon(Wch4,ii) = 0.0_r8
      end do
      if (m_Hice>e8) then
         do ii = top, m_mixTopIndex, 1
            cDOC = sum( m_waterSubCon(Waqdoc:Wtrdoc,ii) )
            m_burialAlCarb(ii:bottom) = m_burialAlCarb(ii:bottom) + &
                  cDOC * m_dZw(ii)
         end do
         m_waterSubCon(Waqdoc,top:m_mixTopIndex) = 0.0_r8
         m_waterSubCon(Wtrdoc,top:m_mixTopIndex) = 0.0_r8
         if (lake_info%hydroconn==1 .or. lake_info%maxdepth>=10) then
            if (m_surfData%Qsi>5d3 .or. m_radPars%season==1) then
               m_waterSubCon(Wo2,top) = 3.5d5
            end if
         end if
      end if
      do ii = top, bottom, 1 
         m_burialAlCarb(ii:bottom) = m_burialAlCarb(ii:bottom) + &
               rfloc(ii) * m_dZw(ii) * dt
         do jj = 1, NPOC, 1
            fdpoc = 1.0 - Fdom(jj)
            rDPOC = (rLPOC(jj,ii)-rRLPOC(jj,ii)) * fdpoc * m_dZw(jj)
            m_burialAtCarb(ii:bottom) = m_burialAtCarb(ii:bottom) + &
                  rDPOC * dt
            m_burialAtCarb(ii) = m_burialAtCarb(ii) + m_sinkPOCPool(jj,ii)* &
                  Kmr(jj)/8.64d4*dt
            if (Vsettl(jj,ii)>0) then
               rsPOC = m_waterPOC(jj,ii) * Vsettl(jj,ii)
               m_sinkPOCPool(jj,ii) = m_sinkPOCPool(jj,ii) - & 
                     m_sinkPOCPool(jj,ii)*Kmr(jj)/8.64d4*dt + &
                     rsPOC*dt - Scsed*dt 
            else
               m_sinkPOCPool(jj,ii) = m_sinkPOCPool(jj,ii) - &
                     m_sinkPOCPool(jj,ii)*Kmr(jj)/8.64d4*dt - &
                     Scsed*dt
            end if
            m_sinkPOCPool(jj,ii) = max(0.0,m_sinkPOCPool(jj,ii))
         end do
      end do
      ! redistribute phytoplankton in winter
      if (isHourNode) then
         if (prv_top/=top .and. top<WATER_LAYER) then
            if (prv_top<top) then
               avgPOC = 0.0_r8
               do ii = prv_top, top-1, 1
                  avgPOC = avgPOC + m_waterPOC(:,ii)*m_dZw(ii)*m_Az(ii)
               end do
               avgPOC = avgPOC / m_dZw(top) / m_Az(top)
               maxPOC = 5d2 * m_chla0 / 0.24
               m_waterPOC(:,top) = m_waterPOC(:,top) + avgPOC
               do ii = 1, NPOC, 1
                  m_waterPOC(ii,top) = min(m_waterPOC(ii,top), maxPOC)
               end do
            else
               tzw = m_dZw(prv_top) * m_Az(prv_top) / sum( m_dZw(top:prv_top)* &
                     m_Az(top:prv_top) )
               avgPOC = m_waterPOC(:,prv_top) * tzw
               do ii = top, prv_top-1, 1
                  m_waterPOC(:,ii) = avgPOC
               end do
            end if
            m_waterPOC(:,1:top-1) = 0.0_r8
         else if (top>=bottom) then
            m_waterPOC = 0.0_r8
         end if
         prv_top = top
      end if
      ! adjust chlorophyll for adaptation and inflow
      call AdjustAlgaeChla(isHourNode, hindx)
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Discretize substance transport equation by Finite Difference Method.
   !          This sub-routine returns time derivatives of dissolved substance
   !          concentration.
   !
   !------------------------------------------------------------------------------
   subroutine CarbonCycleEquation(con, dcon)
      implicit none
      real(r8), intent(in) :: con(NWSUB,WATER_LAYER+1)      ! Unit: umol/m3
      real(r8), intent(out) :: dcon(NWSUB,WATER_LAYER+1)    ! Unit: umol/(m3*s)
      real(r8), dimension(NWSUB) :: qt, dCa, dCb, Qso
      real(r8), dimension(NWSUB,WATER_LAYER+1) :: qb
      real(r8) :: aa, bb, Az1, Az2
      integer :: ii, top, btm

      top = m_lakeWaterTopIndex
      btm = WATER_LAYER + 1
      if (top>WATER_LAYER-4) then
         dcon = 0.0_r8
         return
      end if
      call CalcBottomExchange(con, qb)
      qt = top_fluxes
      dcon(:,1:top-1) = 0.0_r8
      do ii = top, WATER_LAYER+1, 1
         Qso = (/0d0, 0d0, SwQso(ii), 0d0, SwQso(ii), 0d0, SwQso(ii)/)
         if(ii==top) then
            aa = 0.5 * (m_Kv(ii) + m_Kv(ii+1))
            Az1 = m_Az(ii+1)
            dca = (con(:,ii+1) - con(:,ii)) / (m_Zw(ii+1) - m_Zw(ii))
            dcon(:,ii) = (aa*Az1*dca + qb(:,ii)*m_dAz(ii) - qt*m_Az(ii)) / &
                  m_dZw(ii) / m_Az(ii) + rDYN(:,ii) - con(:,ii)*Qso
         else if(ii==WATER_LAYER+1) then
            bb = 0.5 * (m_Kv(ii-1) + m_Kv(ii))
            Az2 = m_Az(ii) 
            dcb = (con(:,ii) - con(:,ii-1)) / (m_Zw(ii) - m_Zw(ii-1))
            dcon(:,ii) = (qb(:,ii)*m_dAz(ii) - bb*Az2*dcb) / m_dZw(ii) / &
                  m_Az(ii) + rDYN(:,ii) - con(:,ii)*Qso
         else
            aa = 0.5 * (m_Kv(ii) + m_Kv(ii+1))
            bb = 0.5 * (m_Kv(ii) + m_Kv(ii-1))
            Az1 = m_Az(ii+1) 
            Az2 = m_Az(ii) 
            dca = (con(:,ii+1) - con(:,ii)) / (m_Zw(ii+1) - m_Zw(ii))
            dcb = (con(:,ii) - con(:,ii-1)) / (m_Zw(ii) - m_Zw(ii-1))
            dcon(:,ii) = (aa*Az1*dca + qb(:,ii)*m_dAz(ii) - bb*Az2*dcb) / &
                  m_dZw(ii) / m_Az(ii) + rDYN(:,ii) - con(:,ii)*Qso
         end if
      end do
      where(con<=0 .and. dcon<0) dcon = 0.0_r8
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Discretize substance transport equation by Finite Difference Method.
   !          This sub-routine returns time derivatives of non-dissolved 
   !          substance concentration (see Riley and Stefan, 1988; Ecologoical
   !          Modeling).
   !
   !------------------------------------------------------------------------------
   subroutine ParticulateEquation(con, dcon)
      implicit none
      real(r8), intent(in) :: con(NPOC,WATER_LAYER+1)     ! Unit: umol/m3
      real(r8), intent(out) :: dcon(NPOC,WATER_LAYER+1)   ! Unit: umol/(m3*s)
      real(r8) :: aa(NPOC), bb(NPOC)
      integer :: ii, top

      top = m_lakeWaterTopIndex
      do ii = top, WATER_LAYER+1, 1
         if (ii==top) then
            aa = 0.0_r8 
            bb = 0.5 * ( con(:,ii+1)*Vsettl(:,ii+1) + &
                  con(:,ii)*Vsettl(:,ii) ) * m_Az(ii+1)
         else if (ii==WATER_LAYER+1) then
            aa = 0.5 * ( con(:,ii-1)*Vsettl(:,ii-1) + &
                  con(:,ii)*Vsettl(:,ii) ) * m_Az(ii)
            bb = m_waterPOC(:,ii) * max(Vsettl(:,ii), (/0.0,0.0/)) * &
                  m_Az(ii)
         else
            aa = 0.5 * con(:,ii-1) * Vsettl(:,ii-1) * m_Az(ii)
            bb = 0.5 * con(:,ii+1) * Vsettl(:,ii+1) * m_Az(ii+1)
         end if
         dcon(:,ii) = (aa - bb) / m_dZw(ii) / m_Az(ii) + rPDYN(:,ii) - &
               con(:,ii)*SwQso(ii) + RsPOCLoad(:,ii)
      end do
      dcon(:,1:top-1) = 0.0_r8
      where(con<=0 .and. dcon<0) dcon = 0.0_r8
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Adjust negative dissolved gas concentrations (project negative 
   !          values to zero) ("Non-negative solutions of ODEs", Shampine, L., 
   !          2005).
   !
   !------------------------------------------------------------------------------
   subroutine AdjustNegativeConcentrations()
      implicit none

      where (m_waterSubCon<0) m_waterSubCon = 0.0_r8
      where (m_waterPOC<e8) m_waterPOC = 0.0_r8
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: calculate carbon recycle reaction rates.
   !
   !          Important: for photosynthesis and CDOM photodegradation, the
   !          scalar irradiance should be used to calculate the rates.
   !
   !------------------------------------------------------------------------------
   subroutine CalcCarbonCycleRates(isHourNode)
      implicit none
      logical, intent(in) :: isHourNode
      real(r8) :: LPOC(NPOC), Chla(NPOC)
      real(r8) :: rDPOC, temp, SRP, Dco2
      real(r8) :: Do2, Dch4, aqDOC, trDOC
      integer :: ii, top, ltype

      top = m_lakeWaterTopIndex
      ltype = lake_info%itype
      rCDOM(1:top-1) = 0.0_r8
      rGPP(:,1:top-1) = 0.0_r8
      rLPOC(:,1:top-1) = 0.0_r8
      rRLPOC(:,1:top-1) = 0.0_r8
      rRDOC(:,1:top-1) = 0.0_r8
      rOCH4(1:top-1) = 0.0_r8
      rfloc(1:top-1) = 0.0_r8
      do ii = top, WATER_LAYER+1, 1
         temp = max(m_waterTemp(ii), T0)
         Dch4 = m_waterSubCon(Wch4,ii)
         Do2 = m_waterSubCon(Wo2,ii)
         Dco2 = m_waterSubCon(Wco2,ii)
         SRP = m_waterSubCon(Wsrp,ii)
         aqDOC = m_waterSubCon(Waqdoc,ii)
         trDOC = m_waterSubCon(Wtrdoc,ii)
         LPOC = m_waterPOC(:,ii)
         Chla = 1d-3 * m_rChl2C(:,ii) * LPOC
         rfloc(ii) = trDOC * floc
         
         if (isHourNode) then
            ! incident PAR radiation
            if (m_Hsnow<e8) then
               call GetIncidentPAR(m_wvln, m_fsphot(:,ii), Ipar(ii))
            else
               Ipar(ii) = 0.0_r8
            end if

            ! update algae densities
            call UpdateAlgaeDensity(Ipar(ii), 3.6d3, RhoA(:,ii))

            ! photosynthesis, photochemical and microbial DOC degradation,
            ! algae metabolic loss, and CH4 oxidation
            call Photosynthesis(Chla, Dco2, temp, SRP, Ipar(ii), rGPP(:,ii))
            call PhotoDegradation(ltype, trDOC, m_wvln, m_fsphot(:,ii), &
                  rCDOM(ii))
            call MicrobialRespiration((/aqDOC,trDOC/), temp, Do2, rRDOC(:,ii))
            call MetabolicLoss(LPOC, temp, rLPOC(:,ii), rRLPOC(:,ii))
            ! call POCDecomposition(DPOC, temp, Do2, rDPOC)
            call Methanotrophy(Dch4, Do2, temp, rOCH4(ii))
         end if

         if (Do2<minDo2) then
            rCDOM(ii) = 0.0_r8
            rRDOC(:,ii) = 0.0_r8
            rRLPOC(:,ii) = 0.0_r8
         end if

         if (Do2<minDo2 .or. Dch4<minDch4) then
            rOCH4(ii) = 0.0_r8
         end if
         
         if (Dco2<minDco2) then
            rGPP(:,ii) = 0.0_r8
         end if
      end do

      ! dynamics rates of dissolved substances
      ! 2.75*rRDOC(2,:) is a compensation for non-DOC oxidation
      rDYN(Wn2,:) = m_gasExchange(Wn2,:)
      rDYN(Wo2,:) = sum(rGPP,1) - rCDOM - rRDOC(1,:) - 2.75*rRDOC(2,:) - &
                    sum(rRLPOC,1) + SwDOLoad - 2.0*rOCH4 + &
                    m_gasExchange(Wo2,:)
      rDYN(Wco2,:) = -sum(rGPP,1) + rCDOM + sum(rRDOC,1) + & 
                     sum(rRLPOC,1) + rDIC2DOC * WtCLoad + &
                     SwDICLoad + rOCH4 + m_gasExchange(Wco2,:)
      rDYN(Wch4,:) = -rOCH4 + m_gasExchange(Wch4,:)
      rDYN(Wsrp,:) = (rCDOM + sum(rRDOC,1) - sum(rGPP,1))/YC2P_POM + &
                     SwSRPLoad
      rDYN(Waqdoc,:) = -rRDOC(1,:) + Fdom(small_ppk)*(rLPOC(small_ppk,:)- &
                       rRLPOC(small_ppk,:)) + Fdom(large_ppk)* &
                       (rLPOC(large_ppk,:)-rRLPOC(small_ppk,:))
      rDYN(Wtrdoc,:) = -rCDOM - rRDOC(2,:) - rfloc + WtCLoad + &
                       SwDOCLoad
                        
      ! dynamics rates of particulate substances
      rPDYN = rGPP - rLPOC + SwPOCLoad
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: update POM settling velocity (Stokes law)
   !          Phytoplankton motion in SBL follows MacIntyre (1998).
   !
   !------------------------------------------------------------------------------
   subroutine UpdatePOMSettlingVelocity()
      implicit none
      real(r8) :: dnw, dnp, dnm
      real(r8) :: vs1, vs2, Hcline
      integer :: ii, top, bottom

      if (m_Hice>e8) then
         Vsettl = 0.0_r8
         return
      end if

      top = m_lakeWaterTopIndex
      bottom = WATER_LAYER + 1
      Hcline = 0.5 * (m_HbLayer(1) - m_HbLayer(2) + m_Zw(bottom))
      Vsettl(:,1:top-1) = 0.0_r8
      do ii = top, bottom, 1
         dnw = m_wrho(ii) 
         dnp = RhoA(small_ppk,ii)
         dnm = RhoA(large_ppk,ii)
         !vs1 = CalcSettlingVelocity(dnw, dnp, daPico, m_dVsc(ii))
         !vs2 = CalcSettlingVelocity(dnw, dnm, daMicro, m_dVsc(ii))
         vs1 = 9.838d-8
         vs2 = 8.68d-6
         if (ii==top) then
            if (ii<m_mixTopIndex) then
               vs1 = 0.0_r8
               vs2 = 0.0_r8
            else
               vs1 = max(0.0_r8, vs1)
               vs2 = max(0.0_r8, vs2)
            end if
         else if (m_Zw(ii)<=Hcline) then
            vs1 = 0.0_r8
            vs2 = 0.0_r8
         end if
         Vsettl(:,ii) = max( min((/vs1,vs2/), Vs0), -Vs0 ) 
      end do 
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Calculate gas flux via diffusive transfer
   !      The surface gas concentration is calculated from the top 20 cm layers
   !      (Schubert et al., 2012).
   !      When the maximum snow depth is exceeded, the accumulated gas can be
   !      emitted to the atmosphere.
   !
   !------------------------------------------------------------------------------
   subroutine CalcSurfaceExchange(con, fluxes)
      implicit none
      real(r8), intent(in) :: con(NWSUB)        ! units: umol/m3
      real(r8), intent(out) :: fluxes(NWSUB)    ! units: umol/m2/s
      real(r8) :: Ceq, pH, temp, pressure
      real(r8) :: mixing_ratio(NGAS)
      real(r8) :: fehn(NGAS)
      integer :: top, gas

      top = 1
      if (m_Hice>e8) then
         fluxes = 0.0_r8
      else
         pH = LKpH(lake_info%itype)
         temp = m_waterTemp(top)
         ! maximum saturation of O2 is 50% [Holgerson et al., 2016]
         mixing_ratio = (/Xn2, Xo2, 1.0d-6*m_radPars%qCO2, Xch4/)
         fehn = 1.0_r8
         do gas = Wn2, Wch4, 1
            pressure = mixing_ratio(gas) * m_surfData%pressure
            Ceq = CalcEQConc(gas, temp, pH, pressure)
            fluxes(gas) = fehn(gas) * Kg(gas) * (con(gas) - Ceq)
         end do
         fluxes(Wsrp) = -AePLoad
         fluxes(Waqdoc) = 0.0_r8
         fluxes(Wtrdoc) = -RfCLoad - AeCLoad
      end if
   end subroutine
   
   subroutine CalcBottomExchange(con, fluxes)
      implicit none
      real(r8), intent(in) :: con(NWSUB,WATER_LAYER+1)      ! units: umol/m3
      real(r8), intent(out) :: fluxes(NWSUB,WATER_LAYER+1)  ! units: umol/m2/s
      real(r8), dimension(NWSUB,NCOL) :: qb
      integer :: ii, icol, indx, top

      do icol = 1, NCOL, 1
         indx = COUNT(m_soilColInd<=icol)
         if (indx<m_lakeWaterTopIndex) then
            qb(:,icol) = 0.0_r8
         else
            ! bottom dissolved substance fluxes
            qb(Wn2:Wsrp,icol) = m_Ktb(indx) * (m_sedSubCon(:,icol,1) - &
                  con(Wn2:Wsrp,indx)) / DeltaD
            do ii = Wn2, Wo2, 1
               qb(ii,icol) = min(0.0, qb(ii,icol))
            end do
            do ii = Wco2, Wsrp, 1
               qb(ii,icol) = max(0.0, qb(ii,icol))
            end do
            qb(Waqdoc:Wtrdoc,icol) = 0.0_r8
         end if
      end do

      ! distribute to different layers
      top = m_lakeWaterTopIndex
      fluxes(:,1:top-1) = 0.0_r8
      do ii = top, WATER_LAYER+1, 1
         indx = m_soilColInd(ii)
         fluxes(:,ii) = qb(:,indx)
      end do
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: DOC and POC inflow and outflow (Hanson et al., 2014 Limnol.
   !          Oceanogr.; Buffam et al., 2011 GCB; ...).
   !
   !------------------------------------------------------------------------------
   subroutine DeriveSubLateralFlux()
      implicit none
      real(r8) :: fcanopy, fwlnd, subflow, vol, units
      real(r8) :: DOCwt, Qsifrc, Qsofrc, pr
      integer  :: idxTop, idxBtm, ii

      pr = 2.0 * sqrt( PI*lake_info%Asurf )
      if (m_Hice<e8) then
         ! Precipitation carbon load (umol/m2/s)
         RfCLoad = DOCrf / MasC * 1.0d+6 * m_surfData%rainfall
         ! Aerial carbon load from canopy litter fall (umol/m2/s)
         fcanopy = 0.2 + 0.8 * m_ftree
         units = 1.0d+6 / MasC / SECOND_OF_DAY
         AeCLoad = fcanopy * DOCae * units * pr / lake_info%Asurf
      else
         RfCLoad = 0.0_r8
         AeCLoad = 0.0_r8
      end if

      ! Wetland carbon load from sub-surface flow (umol/m3/s)
      WtCLoad = 0.0_r8
      if (m_Hice<e8) then
         idxTop = m_mixTopIndex
         idxBtm = WATER_LAYER + 1
         vol = sum( m_Az(idxTop:idxBtm) * m_dZw(idxTop:idxBtm) )
         subflow = m_surfData%Qgw / vol
      else
         idxTop = 1
         idxBtm = WATER_LAYER + 1
         subflow = 0.0_r8
      end if
      fwlnd = 0.2 + 0.8 * m_fwlnd
      DOCwt = fwlnd * 1.0d6 * sa_params(Param_DOCwt) * subflow
      WtCLoad(idxTop:idxBtm) = DOCwt

      ! Stream-water flow carbon and phosphorus load (umol/m3/s)
      if (lake_info%hydroconn==0) then
         SwDOCLoad = 0.0_r8
         SwDICLoad = 0.0_r8
         SwSRPLoad = 0.0_r8
         SwPOCLoad = 0.0_r8
         SwDOLoad = 0.0_r8
         SwQso = 0.0_r8
         return
      end if

      call DichotomySectionSearch(m_wrho, m_surfData%dQsi, idxTop)
      idxBtm = WATER_LAYER + 1
      vol = sum( m_dZw(idxTop:idxBtm) * m_Az(idxTop:idxBtm) )
      if (m_Hice<e8) then
         Qsifrc = m_surfData%Qsi / vol
         Qsofrc = m_surfData%Qso / vol
      else
         Qsifrc = 0.0_r8
         Qsofrc = 0.0_r8
      end if
      do ii = 1, WATER_LAYER+1, 1
         if (ii>=idxTop .and. ii<=idxBtm) then
            SwDOCLoad(ii) = Qsifrc * m_surfData%DOCQsi
            SwDICLoad(ii) = Qsifrc * m_surfData%DICQsi
            SwSRPLoad(ii) = Qsifrc * m_surfData%SRPQsi
            SwQso(ii) = Qsofrc
         else
            SwDOCLoad(ii) = 0.0_r8
            SwDICLoad(ii) = 0.0_r8
            SwSRPLoad(ii) = 0.0_r8
            SwQso(ii) = 0.0_r8
         end if
      end do
      idxTop = m_lakeWaterTopIndex 
      idxBtm = m_mixTopIndex
      vol = sum( m_dZw(idxTop:idxBtm)*m_Az(idxTop:idxBtm) )
      if (m_Hice<e8) then
         Qsifrc = m_surfData%Qsi / vol
      else
         Qsifrc = 0.0_r8
      end if
      do ii = 1, WATER_LAYER+1, 1
         SwDOLoad(ii) = 0.0_r8 
         if (ii>=idxTop .and. ii<=idxBtm) then
            SwPOCLoad(:,ii) = 0.5 * Qsifrc * m_surfData%POCQsi 
         else
            SwPOCLoad(:,ii) = 0.0_r8
         end if
      end do
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Adjust algae chlorophyll hourly caused by adaptation and inflow.
   !
   !------------------------------------------------------------------------------
   subroutine AdjustAlgaeChla(isHourNode, hindx) 
      implicit none
      logical, intent(in) :: isHourNode
      integer(i8), intent(in) :: hindx
      real(r8) :: temp, SRP
      integer :: top

      top = m_lakeWaterTopIndex
      ! adjustment due to adaptation
      if (isHourNode .and. mod(hindx-1,24)==12 .and. &
            (m_Hsnow<e8 .and. m_Hgrayice<e8) .and. top<=WATER_LAYER+1) then
         temp = max(m_waterTemp(top), T0)
         SRP = m_waterSubCon(Wsrp,top)
         call CalcChl2CRatio(Ipar, m_waterIce, temp, SRP, m_rChl2C)          
      end if
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Get O2 and CO2 production rate.
   !
   !------------------------------------------------------------------------------
   subroutine GetO2ProductionRate(o2pro)
      implicit none
      real(r8), intent(out) :: o2pro   ! units: umol/m3/s
      integer :: ii

      o2pro = 0.0_r8
      do ii = 1, NPOC, 1
         o2pro = o2pro + sum(rGPP(ii,:)*m_dZw*m_Az) / sum(m_dZw*m_Az) 
      end do
   end subroutine

   subroutine GetCO2ProductionRate(pco2pro, bco2pro, rco2pro, rco2ch4)
      implicit none
      real(r8), intent(out) :: pco2pro    ! units: umol/m3/s
      real(r8), intent(out) :: bco2pro    ! units: umol/m3/s
      real(r8), intent(out) :: rco2pro    ! units: umol/m3/s
      real(r8), intent(out) :: rco2ch4    ! units: umol/m3/s
      integer :: ii

      pco2pro = sum(rCDOM*m_dZw*m_Az) / sum(m_dZw*m_Az)
      bco2pro = 0.0_r8
      do ii = 1, NDOC, 1
         bco2pro = bco2pro + sum(rRDOC(ii,:)*m_dZw*m_Az) / sum(m_dZw*m_Az)
      end do
      rco2pro = 0.0_r8
      do ii = 1, NPOC, 1
         rco2pro = rco2pro + sum(rRLPOC(ii,:)*m_dZw*m_Az) / sum(m_dZw*m_Az)
      end do
      rco2ch4 = sum(rOCH4*m_dZw*m_Az) / sum(m_dZw*m_Az)
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: pCO2 equivalent mixing ratio at 0.39m.
   !
   !------------------------------------------------------------------------------
   subroutine GetpCO2MixingRatio(mpCO2, mpCH4)
      implicit none
      real(r4), intent(out) :: mpCO2(WATER_LAYER+1)   ! units: ppm
      real(r4), intent(out) :: mpCH4(WATER_LAYER+1)   ! units: ppm
      real(r8) :: zz, ps, temp, henry
      real(r8) :: pCO2, pCH4, henry2, pH
      integer :: ii, indx

      do ii = 1, WATER_LAYER+1, 1
         ps = m_surfData%pressure + Roul*G*m_Zw(ii)
         if (m_waterIce(ii)>e8) then
            mpCO2(ii) = 0.0_r4
            mpCH4(ii) = 0.0_r4
         else
            temp = m_waterTemp(ii)
            pH = LKpH(lake_info%itype)
            henry = CalcHenrySolubility(Wco2, temp, pH)
            henry2 = CalcHenrySolubility(Wch4, temp, pH)
            pCO2 = m_waterSubCon(Wco2,ii)
            pCH4 = m_waterSubCon(Wch4,ii)
            mpCO2(ii) = REAL( 1.0d6 * pCO2 / henry / ps )
            mpCH4(ii) = REAL( 1.0d6 * pCH4 / henry2 / ps )
         end if
      end do
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: convective mixing of dissolved substances.
   !
   !------------------------------------------------------------------------------
   subroutine ConvectiveMixing()
      implicit none
      real(r8) :: cavg(NWSUB)
      real(r8) :: tzw, dzw, Vz
      integer :: top, ii

      ! convective mixing
      top = m_lakeWaterTopIndex
      if (m_mixTopIndex>top) then
         cavg = 0.0_r8
         tzw = 0.0_r8
         do ii = top, m_mixTopIndex, 1
            Vz = m_dZw(ii) * m_Az(ii)
            tzw = tzw + Vz
            cavg = cavg + m_waterSubCon(:,ii)*Vz
         end do
         cavg = cavg / tzw
         do ii = top, m_mixTopIndex, 1
            m_waterSubCon(:,ii) = cavg
         end do
      end if
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: Initialize water gas profiles.
   !
   !------------------------------------------------------------------------------
   subroutine InitializeCarbonStateVariables()
      implicit none
      real(r8) :: pGas, temp, pH
      real(r8) :: mixing_ratio(NGAS)
      integer :: gas, ii

      pH = LKpH(lake_info%itype)
      mixing_ratio = (/Xn2, Xo2, Xco2, Xch4/)
      do ii = 1, WATER_LAYER+1, 1
         temp = m_waterTemp(ii)
         do gas = Wn2, Wco2, 1
            pGas = mixing_ratio(gas) * P0   ! gas partial pressure
            m_waterSubCon(gas,ii) = CalcEQConc(gas, temp, pH, pGas)
         end do
      end do
      m_waterSubCon(Wch4,:) = 0.0_r8
      
      m_waterSubCon(Wsrp,:) = 1.0d3 * 0.03
      m_waterSubCon(Waqdoc,:) = 0.0_r8
      m_waterSubCon(Wtrdoc,:) = 1.0d6 * 0.38
      m_rChl2C = 0.24
      m_waterPOC = 5d2 * 1.0 / 0.24

      m_gasExchange = 0.0_r8
      m_burialAtCarb = 0.0_r8
      m_burialAlCarb = 0.0_r8
      m_sinkPOCPool = 0.0_r8
   end subroutine

end module carbon_cycle_mod 
