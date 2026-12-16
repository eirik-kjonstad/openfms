program test_libndi_rejection
   use GlobalModule
   use TrajectoryModule
   use TrajectoryCalcsModule, only: FMS_Forces
   use InterfaceLibNDIModule, only: RunLibNDI
   use ElecStrucModule, only: eszAnalyticForces
   use ndi_fortran_api, only: backend_rejected, destroyed_sessions, matrix_reads
   implicit none
   type(T_Trajectory) :: trajectory
   real(DefReal) :: force(3)
   integer :: errors = 0
   character(len=512) :: line
   integer :: ios
   logical :: found_reason

   open (newunit=fmiOut, status='scratch')
   call set_error_handler(capture_error)
   glzTimestepRejection = .true.
   glzDieOnMinStep = .true.
   gldCurrentTStep = 5.0d0
   gldMinTimeStep = 0.001d0
   gliModel = glModelType%LIBNDI
   eszAnalyticForces = .true.
   call trajectory%create(numparticles=1, numstates=1)
   trajectory%StateID = 1
   trajectory%ElecStruc%PotEn = 42.0d0
   trajectory%ElecStruc%DerivMat = 43.0d0
   call FMS_RejectStep(.false.)

   ! Exercise the original failure through the real force accessor and interface.
   force = FMS_Forces(trajectory)
   if (.not. FMS_StepRejected()) error stop 'Backend rejection did not reach integrator'
   if (errors /= 0) error stop 'Rejected force request caused a fatal error'
   if (any(force /= 0.0d0)) error stop 'Rejected force returned stale values'
   if (any(trajectory%ESFlags%ZDerivCurrent)) error stop 'Rejected gradient marked current'
   if (any(trajectory%ElecStruc%PotEn /= 42.0d0)) error stop 'Rejected energies stored'
   if (any(trajectory%ElecStruc%DerivMat /= 43.0d0)) error stop 'Rejected gradient stored'
   if (destroyed_sessions /= 1) error stop 'Rejected session was not destroyed'
   if (matrix_reads /= 0) error stop 'Rejected result reached overlap or wavefunction processing'
   rewind (fmiOut)
   found_reason = .false.
   do
      read (fmiOut, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, 'Electronic-state continuity: test rejection.') > 0) found_reason = .true.
   end do
   if (.not. found_reason) error stop 'Backend rejection explanation missing from FMS output'
   backspace (fmiOut)

   ! A subsequent accepted retry must be able to populate forces normally.
   call FMS_RejectStep(.false.)
   backend_rejected = .false.
   force = FMS_Forces(trajectory)
   if (FMS_StepRejected()) error stop 'Accepted retry rejected'
   if (any(force /= [-1.0d0, -2.0d0, -3.0d0])) error stop 'Accepted retry lost gradient'
   if (destroyed_sessions /= 2) error stop 'Accepted session was not destroyed'

   ! Rejected backend data cannot be accepted when caller settings suppress retries.
   backend_rejected = .true.
   glzTimestepRejection = .false.
   call RunLibNDI(trajectory, 1, 1, .false., .true.)
   if (errors /= 1) error stop 'Disabled rejection did not explain failure'
   glzTimestepRejection = .true.
   call FMS_RejectStep(.false.)
   glzDieOnMinStep = .false.
   gldCurrentTStep = gldMinTimeStep
   call RunLibNDI(trajectory, 1, 1, .false., .true.)
   if (errors /= 2) error stop 'Minimum-step suppression did not explain failure'
   if (destroyed_sessions /= 4) error stop 'Suppressed rejection leaked a session'
   close (fmiOut)
contains
   subroutine capture_error(message)
      character(*), intent(in) :: message
      if (index(message, 'LibNDI rejected the electronic structure') /= 1) then
         print *, message
         error stop 'Unexpected fatal error'
      end if
      errors = errors + 1
   end subroutine
end program
