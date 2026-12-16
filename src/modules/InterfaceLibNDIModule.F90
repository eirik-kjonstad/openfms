module InterfaceLibNDIModule
   use GlobalModule, only: DefInt, DefReal, fmiOut, gldEShift, FMS_DieError, FMS_RejectStep, FMS_StepRejected
   use TrajectoryModule
#ifdef OPENFMS_ENABLE_LIBNDI
   use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int64_t
   use ndi_fortran_api, only: ndi_session
   use TerachemModule, only: FMS_CheckOverlap
#endif
   implicit none
   private
   public :: RunLibNDI

contains

   !> Request electronic structure from eT through LibNDI.
   subroutine RunLibNDI(trajectory, state_i, state_j, calculate_coupling, calculate_gradient)
      type(T_Trajectory), intent(inout) :: trajectory
      integer(DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling, calculate_gradient
#ifdef OPENFMS_ENABLE_LIBNDI
      type(ndi_session) :: session
      integer(c_int64_t) :: i, j
      integer(c_int64_t), allocatable :: gradient(:), coupling(:)
      real(DefReal), allocatable :: energies(:), overlap(:, :)
#ifdef OPENFMS_LIBNDI_HAS_REJECTION_REASON
      character(:), allocatable :: reason
#endif

      i = int(state_i, c_int64_t)
      j = int(state_j, c_int64_t)
      ! Unallocated selectors are absent optional arguments in the LibNDI API.
      if (calculate_gradient) then
         if (calculate_coupling .or. i /= j) call FMS_DieError('Invalid LibNDI gradient request.')
         gradient = [i]
      else if (calculate_coupling) then
         if (i == j) call FMS_DieError('LibNDI coupling requires two distinct states.')
         coupling = [i, j]
      end if

      session = ndi_session('et', n_atoms=int(trajectory%NumParticles, c_int64_t), &
                            n_states=int(trajectory%NumStates, c_int64_t), geometry=trajectory%get_pos(), &
                            exists_previous_wavefunction=trajectory%ESFlags%zESExists, &
                            previous_state_vectors=trajectory%ElecStruc%OldCIVecs, &
                            previous_orbitals=trajectory%ElecStruc%OldOrbitals, &
                            id=int(trajectory%TrajID, c_int), time=real(trajectory%get_time(), c_double), &
                            gradient=gradient, coupling=coupling)
      call session%run()

      ! A rejected calculation has no usable overlaps, energies or derivatives.
      if (session%step_rejected()) then
         write (fmiOut, '(a,i0,a)') 'Step rejected by LibNDI (trajectory ', trajectory%TrajID, ').'
#ifdef OPENFMS_LIBNDI_HAS_REJECTION_REASON
         reason = session%rejection_reason()
         if (len_trim(reason) > 0) write (fmiOut, '(a)') reason
#endif
         flush (fmiOut)
         call session%destroy()
         call FMS_RejectStep(.true.)
         if (.not. FMS_StepRejected()) then
            call FMS_DieError('LibNDI rejected the electronic structure, but timestep rejection is disabled '// &
                              'or suppressed at the minimum timestep.')
         end if
         return
      end if

      overlap = session%get_state_overlap_matrix()
      call FMS_CheckOverlap(trajectory, overlap, trajectory%NumStates)
      if (FMS_StepRejected()) then
         write (fmiOut, '(a,i0,a)') 'Step rejected by OpenFMS electronic-state overlap check (trajectory ', trajectory%TrajID, ').'
         call session%destroy()
         return
      end if

      associate (es => trajectory%ElecStruc, flags => trajectory%ESFlags)
         energies = session%get_energies()
         es%PotEn(i) = gldEShift + energies(i)
         es%PotEn(j) = gldEShift + energies(j)
         flags%ZPotEnCurrent = .true.

         if (calculate_gradient) then
            es%DerivMat(i, i, :) = session%get_gradient(i)
            flags%ZDerivCurrent(i, i) = .true.
         else if (calculate_coupling) then
            es%DerivMat(i, j, :) = session%get_coupling(i, j)
            es%DerivMat(j, i, :) = -es%DerivMat(i, j, :)
            flags%ZDerivCurrent(i, j) = .true.
            flags%ZDerivCurrent(j, i) = .true.
         end if

         ! Keep the wavefunction for the next overlap calculation.
         es%OldOrbitals = session%get_orbitals()
         es%OldCIVecs = transpose(session%get_state_vectors())
         flags%zESExists = .true.
      end associate
      call session%destroy()
#else
      call FMS_DieError('OpenFMS was built without the LibNDI backend.')
#endif
   end subroutine RunLibNDI
end module InterfaceLibNDIModule
