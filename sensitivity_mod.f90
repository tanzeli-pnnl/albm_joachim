module sensitivity_mod
!---------------------------------------------------------------------------------
! Purpose: this module governs the sensitivity analysis of the bLake model
!
!---------------------------------------------------------------------------------
   use shr_ctrl_mod
   use shr_typedef_mod
   use shr_param_mod
   use sim_coupler_mod
   use read_data_mod
   use io_utilities_mod
   use ifport 
   use mpi

   implicit none
   private
   public :: RunSensitivity 
   ! current sample Id 
   integer :: cur_sample

contains
   subroutine RunSensitivity(taskid, numprocs, arg)
      implicit none
      integer, intent(in) :: taskid
      integer, intent(in) :: numprocs
      character(len=*), intent(in) :: arg
      real(r8), allocatable :: samples(:,:)     ! generated samples
      integer, allocatable :: sampleIds(:)
      integer, parameter :: ndid = 400
      integer :: ii, cnt, minid, maxid, err
      integer :: sampleId, idx, nsample, itmp
      integer :: nlake, minlakeid, maxlakeid
      integer :: jj, lakeId
      integer :: sample_next_range(2)
      character(cx) :: script

      allocate(sampleIds(numprocs))
      minid = minval(sample_range)
      maxid = maxval(sample_range)
      nsample = maxid - minid + 1

      minlakeid = minval(lake_range)
      maxlakeid = maxval(lake_range)
      nlake = maxlakeid - minlakeid + 1

      if (masterproc) then
         print "(A, I0, A, I0)", 'Run lakes from ', minlakeid, ' to ', maxlakeid
         print "(A, I0, A, I0)", 'Run samples from ', minid, ' to ', maxid
      end if

      call DoSensitivityWarmup(minid)

      ! check the end sample id, if not end, refresh the sample range
      ! and restart with a new job
      !if (masterproc .and. (.NOT. DEBUG)) then
      !   if (maxid<NMAXSAMPLE) then
      !      sample_next_range = sample_range
      !      sample_range = (/minid+ndid, min(maxid+ndid,NMAXSAMPLE)/)
      !      call WriteSimulationSettings(arg)
      !      call GetFullFileName('bLakeJob.sub', script)
      !      script = "sbatch " // trim(script)
      !      err = system(trim(script))
      !      print "(A, I0)", "A new job is submitted. Return = ", err
      !      sample_range = sample_next_range
      !   end if
      !end if

      allocate(samples(NMAXSAMPLE,NPARAM))
      if (masterproc) then
         call ReadParameterSamples(NMAXSAMPLE, samples)
      end if
      do ii = 1, NPARAM, 1
         call MPI_BCAST(samples(:,ii), NMAXSAMPLE, MPI_REAL8, 0, &
                        MPI_COMM_WORLD, err)
      end do
      
      do jj = 1, nlake, 1 
         lakeId = minlakeid + jj - 1 
         call DoSensitivityWarmup(lakeId)
         do cnt = 1, nsample, numprocs
            if (masterproc) then
               if (nsample-cnt+1>=numprocs) then
                  sampleIds = (/(ii, ii = minid+cnt-1, minid+cnt+numprocs-2)/)
               else
                  itmp = nsample - cnt + 1
                  sampleIds(1:itmp) = (/(ii, ii = minid+cnt-1, maxid)/)
                  sampleIds(itmp+1:numprocs) = (/(ii, ii = minid, &
                     minid+numprocs-itmp-1)/)
               end if
            end if
            call MPI_BCAST(sampleIds, numprocs, MPI_INTEGER, 0, MPI_COMM_WORLD, err)
            sampleId = sampleIds(taskid+1)
            cur_sample = sampleId
            call MonteCarloSimulation( lakeId, sampleId, samples(sampleId,:), err )
            print "(A, I0, A, I0, A, I0, A, I0)", "Lake ", lakeId, ": sample ", &
                  sampleId, ", processor ", taskid, ", error ", err
         end do
      end do

      deallocate(samples)
      deallocate(sampleIds)
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: For slave ndoes, run sensitivity simulations for each sample
   !
   !------------------------------------------------------------------------------
   subroutine MonteCarloSimulation(lakeId, sampleId, sample, error)
      implicit none
      integer, intent(in) :: lakeId
      integer, intent(in) :: sampleId
      real(r8), intent(in) :: sample(NPARAM)
      integer, intent(out) :: error
      type(SimTime) :: time, spinup, otime
      integer :: i4ret

      i4ret = SIGNALQQ(SIG$FPE, hand_fpe)
      ! read lake information (i.e. depth, location ...)
      call LoadSensitiveParameters(sample)
      call ReadLakeInfo(lakeId, sampleId)
      time = SimTime(Start_Year, Start_Month, Start_Day, End_Year, &
                     End_Month, End_Day)
      spinup = SimTime(Start_Year-nSpinup, Spinup_Month, Spinup_Day, &
                       Start_Year, Start_Month, Start_Day)
      otime = SimTime(Start_Year, Start_Month, Start_Day, End_Year, &
                      End_Month, End_Day)
      call InitializeSimulation()
      call ModelRun(sampleId, time, spinup, otime, error)
      call ArchiveSensitivityOutput(lakeId, sampleId, otime)
      call FinalizeSimulation()
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: create sensitivity run archive files 
   !
   !------------------------------------------------------------------------------
   subroutine DoSensitivityWarmup(lakeid)
      implicit none
      integer, intent(in) :: lakeid
      type(SimTime) :: time
      character(len=32) :: suffix

      time = SimTime(Start_Year, Start_Month, Start_Day, End_Year, &
                     End_Month, End_Day)
      if (masterproc) then
         write(suffix, "(I0)") lakeid
         call CreateOutputFile(NWLAYER+1, 'zw', 'water layer depth', 'm', suffix)
         !call CreateOutputFile(NSLAYER+1, 'zs', 'sediment layer depth', &
         !                     'm', suffix)
         !call CreateOutputFile(NWLAYER+1, 'Az', 'water layer cross-section area', &
         !                     'm^2', suffix);
         !call CreateOutputFile(NWLAYER+1, 'colindx', 'water layer ' // &
         !                     'connected sediment column index', 'index', suffix)
         if (Thermal_Module) then
            call CreateOutputFile(time, 'snowthick', 'snow cover thickness', &
                                 'm', -9999.0_r4, suffix)
            call CreateOutputFile(time, 'icethick', 'ice cover thickness', &
                                 'm', -9999.0_r4, suffix)
            call CreateOutputFile(time, NWLAYER+1, 'watertemp', 'Z', 'water ' // &
                                 'temperature', 'K', -9999.0_r4, suffix)
         end if
      end if
   end subroutine

   !------------------------------------------------------------------------------
   !
   ! Purpose: some utilities for exceptions: SIG$FPE, SIG$ABORT, SIG$SEGV
   !
   !------------------------------------------------------------------------------
   function hand_fpe(sigid, except)
      !DEC$ ATTRIBUTES C :: hand_fpe
      use ifport
      !use ifcore
      INTEGER(4) :: hand_fpe
      INTEGER(2) :: sigid, except

      if (sigid/=SIG$FPE) then
         hand_fpe = 1
         return
      end if
      select case(except)
         case( FPE$INVALID )
            print *, ' Floating point exception: Invalid number'
         case( FPE$DENORMAL )
            print *, ' Floating point exception: Denormalized number'
         case( FPE$ZERODIVIDE )
            print *, ' Floating point exception: Zero divide'
         case( FPE$OVERFLOW )
            print *, ' Floating point exception: Overflow'
         case( FPE$UNDERFLOW )
            print *, ' Floating point exception: Underflow'
         case( FPE$INEXACT )
            print *, ' Floating point exception: Inexact precision'
         case default
            print *, ' Floating point exception: Non-IEEE type'
      end select
      !CALL TRACEBACKQQ(trim(header), USER_EXIT_CODE=-1)
      print *, 'failed sample ', cur_sample, sa_params 
      hand_fpe = 1
   end function

end module sensitivity_mod
