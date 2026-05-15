module InterfaceLibNDIModule
   use GlobalModule, only: DefReal, DefInt, fmiOut, gldEShift, FMS_DieError, &
                           FMS_StepRejected
   use TrajectoryModule, only: T_Trajectory
   use CheckOverlapModule, only: FMS_CheckOverlap
#ifdef OPENFMS_ENABLE_LIBNDI
   use iso_c_binding, only: c_double, c_int, c_int64_t
   use ndi_fortran_api, only: ndi_backend, ndi_et_backend
#endif
   implicit none
   private

   public :: RunLibNDI

contains

   ! Public subroutine must be compiled even with OPENFMS_ENABLE_LIBNDI=false
   subroutine RunLibNDI(trajectory, state_i, state_j, calculate_coupling, calculate_gradient)
      !!
      !! RunLibNDI
      !!
      !! Requests electronic structure calculation (using the eT program) from LibNDI
      !! and extracts the required data (energies, gradients, derivative coupling elements).
      !!
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

#ifdef OPENFMS_ENABLE_LIBNDI
      type(ndi_backend) :: backend
      real(kind=c_double), allocatable :: geometry(:)

      allocate(geometry(3 * trajectory%NumParticles))

      geometry = trajectory%get_pos()

      if (trajectory%ESFlags%zESExists) then

         if (.not. allocated(trajectory%ElecStruc%OldCIVecs) .or. &
             .not. allocated(trajectory%ElecStruc%OldOrbitals)) then

            call FMS_DieError('Previous CIVecs and Orbitals are not allocated but &
                               & ESExists=true')

         end if

         backend = ndi_et_backend(state_i = int(state_i - 1, kind=c_int64_t), &
                                  state_j = int(state_j - 1, kind=c_int64_t), &
                                  calculate_coupling = calculate_coupling, &
                                  calculate_gradient = calculate_gradient, &
                                  n_atoms = int(trajectory%NumParticles, kind=c_int64_t), &
                                  n_states = int(trajectory%NumStates, kind=c_int64_t), &
                                  geometry = geometry, &
                                  exists_previous_wavefunction = trajectory%ESFlags%zESExists, &
                                  previous_state_vectors = trajectory%ElecStruc%OldCIVecs, &
                                  previous_orbitals = trajectory%ElecStruc%OldOrbitals, &
                                  id = int(trajectory%TrajID, kind=c_int), &
                                  time = real(trajectory%get_time(), kind=c_double))

      else

         backend = ndi_et_backend(state_i = int(state_i - 1, kind=c_int64_t), &
                                  state_j = int(state_j - 1, kind=c_int64_t), &
                                  calculate_coupling = calculate_coupling, &
                                  calculate_gradient = calculate_gradient, &
                                  n_atoms = int(trajectory%NumParticles, kind=c_int64_t), &
                                  n_states = int(trajectory%NumStates, kind=c_int64_t), &
                                  geometry = geometry, &
                                  exists_previous_wavefunction = trajectory%ESFlags%zESExists, &
                                  id = int(trajectory%TrajID, kind=c_int), &
                                  time = real(trajectory%get_time(), kind=c_double))

      end if

      call backend%run()

      call extract_data_from_libndi(backend, &
                                    trajectory, &
                                    state_i, &
                                    state_j, &
                                    calculate_coupling, &
                                    calculate_gradient)

      call backend%destroy()

      deallocate(geometry)

#else
      call FMS_DieError('OpenFMS was built without the LibNDI backend.')
#endif

   end subroutine RunLibNDI


   ! Private helper routines only compiled when OPENFMS_ENABLE_LIBNDI=true
#ifdef OPENFMS_ENABLE_LIBNDI
   subroutine extract_data_from_libndi(backend, trajectory, state_i, &
                                       state_j, calculate_coupling, calculate_gradient)

      type(ndi_backend), intent(inout) :: backend

      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

      real(kind=DefReal), allocatable :: SMat(:, :)

      ! Retrieve state overlap matrix SMat_ij = < prev_i(x0) | current_j(x) >
      SMat = backend%get_state_overlap_matrix()

      ! CheckOverlap may change FMS_StepRejected() to true if
      ! we jump an intersection
      call FMS_CheckOverlap(trajectory, SMat, trajectory%NumStates)

      if (.not. (FMS_StepRejected() .or. backend%step_rejected())) then

         call extract_energies_from_libndi(backend, trajectory, state_i, state_j)

         if (calculate_gradient) call extract_gradient_from_libndi(backend, trajectory, state_i, state_j)
         if (calculate_coupling) call extract_coupling_from_libndi(backend, trajectory, state_i, state_j)

         ! Tell the backend that we are accepting the step
         ! (used to preserve previous accepted state)
         call backend%commit_accepted_step()

         trajectory%ElecStruc%OldOrbitals = backend%get_previous_orbitals()
         trajectory%ElecStruc%OldCIVecs = transpose(backend%get_previous_state_vectors())

      else

         write (fmiOut, *) "Step rejected!"
         write (fmiOut, *) "We will not save MOs and CI vectors from this step."
         flush (fmiOut)

      end if

      trajectory%ESFlags%zESExists = .true.

   end subroutine extract_data_from_libndi


   subroutine extract_energies_from_libndi(backend, trajectory, state_i, state_j)

      type(ndi_backend), intent(inout) :: backend
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: energies(:)

      energies = backend%get_energies()

      if (state_i > trajectory%NumStates .or. state_i < 1 .or. &
          state_j > trajectory%NumStates .or. state_j < 1) then
         call FMS_DieError('Requested libndi states do not match trajectory states.')
      end if

      if (size(energies) /= trajectory%NumStates) then
         call FMS_DieError('Energy array from libndi has the wrong dimension.')
      end if

      if (.not. allocated(trajectory%ElecStruc%PotEn)) then
         call FMS_DieError('Trajectory potential energy array is not allocated.')
      end if

      trajectory%ElecStruc%PotEn(state_i) = gldEShift + energies(state_i)
      trajectory%ElecStruc%PotEn(state_j) = gldEShift + energies(state_j)
      trajectory%ESFlags%ZPotEnCurrent = .true.

   end subroutine extract_energies_from_libndi


   subroutine extract_coupling_from_libndi(backend, trajectory, state_i, state_j)

      type(ndi_backend), intent(inout) :: backend
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: nac(:)

      call check_sanity_derivative_matrix(trajectory)

      if (state_i == 1 .or. state_j == 1) then
         trajectory%ElecStruc%DerivMat(state_i, state_j, :) = 0.0d0
         trajectory%ElecStruc%DerivMat(state_j, state_i, :) = 0.0d0
      else
         nac = backend%get_nac()

         if (size(nac) /= 3 * trajectory%NumParticles) then
            call FMS_DieError('NAC from libndi has the wrong dimension.')
         end if

         trajectory%ElecStruc%DerivMat(state_i, state_j, :) = nac
         trajectory%ElecStruc%DerivMat(state_j, state_i, :) = -nac
      end if

      trajectory%ESFlags%ZDerivCurrent(state_i, state_j) = .true.
      trajectory%ESFlags%ZDerivCurrent(state_j, state_i) = .true.

   end subroutine extract_coupling_from_libndi


   subroutine extract_gradient_from_libndi(backend, trajectory, state_i, state_j)

      type(ndi_backend), intent(inout) :: backend
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: gradient(:)

      call check_sanity_derivative_matrix(trajectory)

      gradient = backend%get_gradient()

      if (size(gradient) /= 3 * trajectory%NumParticles) then
         call FMS_DieError('Gradient from libndi has the wrong dimension.')
      end if

      trajectory%ElecStruc%DerivMat(state_i, state_j, :) = gradient
      trajectory%ESFlags%ZDerivCurrent(state_i, state_j) = .true.

   end subroutine extract_gradient_from_libndi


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

end module InterfaceLibNDIModule
