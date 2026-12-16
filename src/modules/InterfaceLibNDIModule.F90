module InterfaceLibNDIModule
   use GlobalModule, only: DefReal, DefInt, fmiOut, gldEShift, FMS_DieError, FMS_StepRejected, FMS_RejectStep
   use TrajectoryModule
   use CheckOverlapModule, only: FMS_CheckOverlap
#ifdef OPENFMS_ENABLE_LIBNDI
   use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int64_t
   use ndi_fortran_api, only: ndi_session
#endif
   implicit none
   private

   public :: RunLibNDI

contains

   subroutine RunLibNDI(trajectory, state_i, state_j, calculate_coupling, calculate_gradient)
      !!
      !! Requests electronic structure calculation from LibNDI
      !! and extracts the required data (energies, gradients, derivative coupling elements)
      !!
      !! Currently, only the eT electronic structure program is supported as a backend in LibNDI.
      !!
      type(T_Trajectory), intent(inout) :: trajectory

      integer(kind=DefInt), intent(in) :: state_i, state_j

      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

      ! Only compile communication with LibNDI
      ! when it is enabled in OpenFMS
#ifdef OPENFMS_ENABLE_LIBNDI
      type(ndi_session) :: session
      real(kind=c_double), dimension(:), allocatable :: molecular_geometry(:)

      ! Error out if OpenFMS is calling this function with unexpected arguments
      if (calculate_gradient .and. calculate_coupling) then
         call FMS_DieError('OpenFMS unexpectedly requested both gradient and coupling.')
      end if

      if (calculate_gradient .and. state_i /= state_j) then
         call FMS_DieError('OpenFMS requested gradient but state_i /= state_j.')
      end if

      if (calculate_coupling .and. state_i == state_j) then
         call FMS_DieError('OpenFMS requested coupling but state_i = state_j.')
      end if

      ! Create LibNDI session and pass electronic structure request information
      molecular_geometry = trajectory%get_pos()

      session = create_libndi_session(trajectory, &
                                      molecular_geometry, &
                                      state_i, &
                                      state_j, &
                                      calculate_coupling, &
                                      calculate_gradient)

      ! Run electronic structure calculation
      call session%run()

      ! After run, the data can now be extracted from the session
      ! and stored in the trajectory
      call extract_electronic_structure_data_from_session(session, &
                                                          trajectory, &
                                                          state_i, &
                                                          state_j, &
                                                          calculate_coupling, &
                                                          calculate_gradient)

      call session%destroy()

#else
      call FMS_DieError('OpenFMS was built without the LibNDI backend.')
#endif

   end subroutine RunLibNDI

   ! Private helper routines only compiled when LibNDI is enabled
#ifdef OPENFMS_ENABLE_LIBNDI
   pure function as_c_int(value) result(c_value)

      integer(kind=DefInt), intent(in) :: value
      integer(kind=c_int64_t) :: c_value

      c_value = int(value, kind=c_int64_t)

   end function as_c_int

   function create_libndi_session(trajectory, &
                                  molecular_geometry, &
                                  state_i, &
                                  state_j, &
                                  calculate_coupling, &
                                  calculate_gradient) result(session)

      type(T_Trajectory), intent(in) :: trajectory
      real(kind=c_double), dimension(:), intent(in) :: molecular_geometry
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

      type(ndi_session) :: session

      character(len=2), parameter :: backend_name = 'et'

      if (calculate_gradient) then

         session = ndi_session(backend_name, &
                               n_atoms=int(trajectory%NumParticles, kind=c_int64_t), &
                               n_states=int(trajectory%NumStates, kind=c_int64_t), &
                               geometry=molecular_geometry, &
                               exists_previous_wavefunction=trajectory%ESFlags%zESExists, &
                               previous_state_vectors=trajectory%ElecStruc%OldCIVecs, &
                               previous_orbitals=trajectory%ElecStruc%OldOrbitals, &
                               id=int(trajectory%TrajID, kind=c_int), &
                               time=real(trajectory%get_time(), kind=c_double), &
                               gradient=[as_c_int(state_i)])

      else if (calculate_coupling) then

         session = ndi_session(backend_name, &
                               n_atoms=int(trajectory%NumParticles, kind=c_int64_t), &
                               n_states=int(trajectory%NumStates, kind=c_int64_t), &
                               geometry=molecular_geometry, &
                               exists_previous_wavefunction=trajectory%ESFlags%zESExists, &
                               previous_state_vectors=trajectory%ElecStruc%OldCIVecs, &
                               previous_orbitals=trajectory%ElecStruc%OldOrbitals, &
                               id=int(trajectory%TrajID, kind=c_int), &
                               time=real(trajectory%get_time(), kind=c_double), &
                               coupling=[as_c_int(state_i), as_c_int(state_j)])

      else

         session = ndi_session(backend_name, &
                               n_atoms=int(trajectory%NumParticles, kind=c_int64_t), &
                               n_states=int(trajectory%NumStates, kind=c_int64_t), &
                               geometry=molecular_geometry, &
                               exists_previous_wavefunction=trajectory%ESFlags%zESExists, &
                               previous_state_vectors=trajectory%ElecStruc%OldCIVecs, &
                               previous_orbitals=trajectory%ElecStruc%OldOrbitals, &
                               id=int(trajectory%TrajID, kind=c_int), &
                               time=real(trajectory%get_time(), kind=c_double))

      end if

   end function create_libndi_session

   subroutine extract_electronic_structure_data_from_session(session, &
                                                             trajectory, &
                                                             state_i, &
                                                             state_j, &
                                                             calculate_coupling, &
                                                             calculate_gradient)

      type(ndi_session), intent(inout) :: session

      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

      real(kind=DefReal), dimension(:, :), allocatable :: SMat
      character(len=:), allocatable :: rejection_reason

      ! A backend rejection must reach the integrator before it checks whether
      ! forces are current. Rejected results must not update phases or ES data.
      if (session%step_rejected()) then
#ifdef OPENFMS_LIBNDI_HAS_REJECTION_REASON
         rejection_reason = session%rejection_reason()
#else
         rejection_reason = ''
#endif
         if (len_trim(rejection_reason) == 0) rejection_reason = 'No detailed reason supplied by backend.'
         write (fmiOut, '(a,i0,a)') 'Step rejected by LibNDI (trajectory ', trajectory%TrajID, '):'
         write (fmiOut, '(a)') '  '//rejection_reason
         flush (fmiOut)
         call FMS_RejectStep(.true.)
         if (.not. FMS_StepRejected()) then
            call FMS_DieError('LibNDI rejected the electronic structure, but timestep rejection is disabled '// &
                              'or suppressed at the minimum timestep.')
         end if
         return
      end if

      ! Retrieve state overlap matrix
      ! S_ij = < prev_i(x0) | current_j(x) >
      SMat = session%get_state_overlap_matrix()

      ! CheckOverlap may make FMS_StepRejected() => true e.g. in case of intersection jumps
      call FMS_CheckOverlap(trajectory, SMat, trajectory%NumStates)

      if (FMS_StepRejected()) then

         write (fmiOut, '(a,i0,a)') &
            'Step rejected by OpenFMS electronic-state overlap check (trajectory ', trajectory%TrajID, ').'
         flush (fmiOut)

      else

         call extract_energies_from_session(session, trajectory, state_i, state_j)

         if (calculate_gradient) then
            call extract_gradient_from_session(session, trajectory, state_i)
         end if

         if (calculate_coupling) then
            call extract_derivative_coupling_from_session(session, trajectory, state_i, state_j)
         end if

         ! Keep orbitals and state vectors to diabatize against next time around
         trajectory%ElecStruc%OldOrbitals = session%get_orbitals()
         trajectory%ElecStruc%OldCIVecs = transpose(session%get_state_vectors())

         trajectory%ESFlags%zESExists = .true.

      end if

   end subroutine extract_electronic_structure_data_from_session

   subroutine extract_energies_from_session(session, trajectory, state_i, state_j)

      type(ndi_session), intent(inout) :: session
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: energies(:)

      energies = session%get_energies()

      ! gldEShift is OpenFMS's constant energy shift
      ! (typically set to ≈ground state energy)

      ! energies(..) are the actual total electronic energies
      trajectory%ElecStruc%PotEn(state_i) = gldEShift + energies(state_i)
      trajectory%ElecStruc%PotEn(state_j) = gldEShift + energies(state_j)

      trajectory%ESFlags%ZPotEnCurrent = .true.

   end subroutine extract_energies_from_session

   subroutine extract_derivative_coupling_from_session(session, trajectory, state_i, state_j)

      type(ndi_session), intent(inout) :: session
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j

      real(kind=DefReal), allocatable :: nac(:)

      nac = session%get_coupling(as_c_int(state_i), as_c_int(state_j))
      trajectory%ElecStruc%DerivMat(state_i, state_j, :) = nac
      trajectory%ElecStruc%DerivMat(state_j, state_i, :) = -nac

      trajectory%ESFlags%ZDerivCurrent(state_i, state_j) = .true.
      trajectory%ESFlags%ZDerivCurrent(state_j, state_i) = .true.

   end subroutine extract_derivative_coupling_from_session

   subroutine extract_gradient_from_session(session, trajectory, state_i)

      type(ndi_session), intent(inout) :: session
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i

      real(kind=DefReal), allocatable :: gradient(:)

      gradient = session%get_gradient(as_c_int(state_i))
      trajectory%ElecStruc%DerivMat(state_i, state_i, :) = gradient

      trajectory%ESFlags%ZDerivCurrent(state_i, state_i) = .true.

   end subroutine extract_gradient_from_session

#endif

end module InterfaceLibNDIModule
