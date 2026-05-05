module InterfaceeTModule
   use GlobalModule, only: DefReal, DefInt, fmiOut, gldEShift, FMS_DieError, &
                           FMS_StepRejected, FMS_RejectStep, gldMaxEDiff, &
                           glzRejectAllStateFlip
   use TrajectoryModule, only: T_Trajectory
   use CheckOverlapModule, only: FMS_CheckOverlap
#ifdef OPENFMS_ENABLE_ET
   use eT_backend_class, only: eT_backend
   use es_backend_class, only: es_backend
   use parameters, only: i64
#endif
   implicit none
   private

   public :: RuneT

contains

   subroutine RuneT(trajectory, state_i, state_j, calculate_coupling, calculate_gradient)
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

#ifdef OPENFMS_ENABLE_ET
      type(eT_backend), allocatable :: eT
      real(kind=DefReal), allocatable :: geometry(:)

      allocate(geometry(3 * trajectory%NumParticles))
      geometry = trajectory%get_pos()

      eT = eT_backend(int(state_i - 1, kind=i64), &
                         int(state_j - 1, kind=i64), &
                         calculate_coupling, &
                         calculate_gradient, &
                         int(trajectory%NumParticles, kind=i64), &
                         int(trajectory%NumStates, kind=i64), &
                         geometry, &
                         trajectory%ESFlags%zESExists, &
                         trajectory%ElecStruc%OldCIVecs, &
                         trajectory%ElecStruc%OldOrbitals, &
                         trajectory%TrajID, &
                         trajectory%get_time(), &
                         gldEShift, &
                         fmiOut)

      call eT%run()

      call extract_data_from_eT(eT, trajectory, state_i, state_j, calculate_coupling, calculate_gradient)

      deallocate(eT)
      deallocate(geometry)
#else
      call FMS_DieError('OpenFMS was built without the eT/libndi backend.')
#endif
   end subroutine RuneT

#ifdef OPENFMS_ENABLE_ET
   subroutine extract_data_from_eT(eT, trajectory, state_i, state_j, calculate_coupling, calculate_gradient)
      class(es_backend), intent(inout) :: eT
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

      real(kind=DefReal), allocatable :: SMat(:, :)

      SMat = eT%get_SMat()

      call FMS_CheckOverlap(trajectory, SMat, trajectory%NumStates)

      if (.not. (FMS_StepRejected() .or. eT%reject_step())) then
         write (fmiOut, *)
         write (fmiOut, *) "Step accepted; storing eT electronic structure data."
         write (fmiOut, *)
         flush (fmiOut)

         call extract_energies_from_eT(eT, trajectory, state_i, state_j)

         if (calculate_gradient) call extract_gradient_from_eT(eT, trajectory, state_i, state_j)
         if (calculate_coupling) call extract_coupling_from_eT(eT, trajectory, state_i, state_j)

         call eT%record_accepted_backend_request()

         trajectory%ElecStruc%OldOrbitals = eT%get_previous_orbitals()
         trajectory%ElecStruc%OldCIVecs = transpose(eT%get_previous_left_ci_vectors())
      else
         write (fmiOut, *) "Step rejected!"
         write (fmiOut, *) "We will not save MOs and CI vectors from this step."
         flush (fmiOut)
      end if

      trajectory%ESFlags%zESExists = .true.
   end subroutine extract_data_from_eT

   subroutine extract_energies_from_eT(eT, trajectory, state_i, state_j)
      class(es_backend), intent(inout) :: eT
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: energies(:)

      energies = eT%get_energies()

      if (state_i > trajectory%NumStates .or. state_i < 1 .or. &
          state_j > trajectory%NumStates .or. state_j < 1) then
         call FMS_DieError('Requested eT states do not match trajectory states.')
      end if

      if (size(energies) /= trajectory%NumStates) then
         call FMS_DieError('Energy array from eT has the wrong dimension.')
      end if

      if (.not. allocated(trajectory%ElecStruc%PotEn)) then
         call FMS_DieError('Trajectory potential energy array is not allocated.')
      end if

      trajectory%ElecStruc%PotEn(state_i) = gldEShift + energies(state_i)
      trajectory%ElecStruc%PotEn(state_j) = gldEShift + energies(state_j)
      trajectory%ESFlags%ZPotEnCurrent = .true.
   end subroutine extract_energies_from_eT

   subroutine extract_coupling_from_eT(eT, trajectory, state_i, state_j)
      class(es_backend), intent(inout) :: eT
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: nac(:)

      call check_sanity_derivative_matrix(trajectory)

      if (state_i == 1 .or. state_j == 1) then
         trajectory%ElecStruc%DerivMat(state_i, state_j, :) = 0.0d0
         trajectory%ElecStruc%DerivMat(state_j, state_i, :) = 0.0d0
      else
         nac = eT%get_nac()

         if (size(nac) /= 3 * trajectory%NumParticles) then
            call FMS_DieError('NAC from eT has the wrong dimension.')
         end if

         trajectory%ElecStruc%DerivMat(state_i, state_j, :) = nac
         trajectory%ElecStruc%DerivMat(state_j, state_i, :) = -nac
      end if

      trajectory%ESFlags%ZDerivCurrent(state_i, state_j) = .true.
      trajectory%ESFlags%ZDerivCurrent(state_j, state_i) = .true.
   end subroutine extract_coupling_from_eT

   subroutine extract_gradient_from_eT(eT, trajectory, state_i, state_j)
      class(es_backend), intent(inout) :: eT
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: gradient(:)

      call check_sanity_derivative_matrix(trajectory)

      gradient = eT%get_gradient()

      if (size(gradient) /= 3 * trajectory%NumParticles) then
         call FMS_DieError('Gradient from eT has the wrong dimension.')
      end if

      trajectory%ElecStruc%DerivMat(state_i, state_j, :) = gradient
      trajectory%ESFlags%ZDerivCurrent(state_i, state_j) = .true.
   end subroutine extract_gradient_from_eT

   subroutine check_sanity_derivative_matrix(trajectory)
      type(T_Trajectory), intent(in) :: trajectory

      if (.not. allocated(trajectory%ElecStruc%DerivMat)) then
         call FMS_DieError('Trajectory derivative array is not allocated.')
      end if

      if (size(trajectory%ElecStruc%DerivMat, 1) /= trajectory%NumStates .or. &
          size(trajectory%ElecStruc%DerivMat, 2) /= trajectory%NumStates .or. &
          size(trajectory%ElecStruc%DerivMat, 3) /= 3 * trajectory%NumParticles) then
         call FMS_DieError('Trajectory derivative array has wrong dimensions.')
      end if
   end subroutine check_sanity_derivative_matrix
#endif

end module InterfaceeTModule
