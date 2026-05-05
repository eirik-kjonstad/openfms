module InterfaceeTModule
   use GlobalModule, only: DefReal, DefInt, fmiOut, gldEShift, FMS_DieError, &
                           FMS_StepRejected, FMS_RejectStep, gldMaxEDiff, &
                           glzRejectAllStateFlip
   use TrajectoryModule, only: T_Trajectory
#ifdef OPENFMS_ENABLE_ET
   use eT_module, only: eT_runner, new_eT_runner, set_accepted_scc_state_for_trajectory
   use parameters, only: i64
#endif
   implicit none
   private

   public :: RuneT, SeedSCCRestartState

contains

   subroutine RuneT(trajectory, state_i, state_j, calculate_coupling, calculate_gradient)
      type(T_Trajectory), intent(inout) :: trajectory
      integer(kind=DefInt), intent(in) :: state_i, state_j
      logical, intent(in) :: calculate_coupling
      logical, intent(in) :: calculate_gradient

#ifdef OPENFMS_ENABLE_ET
      type(eT_runner), allocatable :: eT
      real(kind=DefReal), allocatable :: geometry(:)

      allocate(geometry(3 * trajectory%NumParticles))
      geometry = trajectory%get_pos()

      eT = new_eT_runner(int(state_i - 1, kind=i64), &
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

   subroutine SeedSCCRestartState(trajectory_id, scc_enabled, scc_state_a, scc_state_b)
      integer(kind=DefInt), intent(in) :: trajectory_id
      logical, intent(in) :: scc_enabled
      integer(kind=DefInt), intent(in) :: scc_state_a, scc_state_b

#ifdef OPENFMS_ENABLE_ET
      call set_accepted_scc_state_for_trajectory(trajectory_id, &
                                                 scc_enabled, &
                                                 scc_state_a, &
                                                 scc_state_b, &
                                                 fmiOut)
#else
      continue
#endif
   end subroutine SeedSCCRestartState

#ifdef OPENFMS_ENABLE_ET
   subroutine extract_data_from_eT(eT, trajectory, state_i, state_j, calculate_coupling, calculate_gradient)
      class(eT_runner), intent(inout) :: eT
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
      class(eT_runner), intent(inout) :: eT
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
      class(eT_runner), intent(inout) :: eT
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
      class(eT_runner), intent(inout) :: eT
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

   subroutine FMS_CheckOverlap(T1, SMat, nstate)
      type(T_Trajectory), intent(inout) :: T1
      integer(kind=DefInt), intent(in) :: nstate
      real(kind=DefReal), intent(in) :: SMat(nstate, nstate)

      integer(kind=DefInt) :: IState, JState, ioccstate
      real(kind=DefReal) :: SCI_II, SCI_IJ, SCI_JI, SCI_JJ
      real(kind=DefReal) :: E_occ, E_I, E_J, E_occ_old, E_I_old, E_J_old
      logical :: ImportantState

1999  format('========================================================')
2000  format("WARNING: Trajectory jumped an intersection.")

      if (.not. T1%ESFlags%zESExists) then
         if (allocated(T1%ElecStruc%ElecPhase)) T1%ElecStruc%ElecPhase = 1.0d0
         return
      end if

      ioccstate = T1%StateID

      do IState = 2, T1%NumStates
         do JState = 1, IState - 1
            SCI_II = SMat(IState, IState)
            SCI_JJ = SMat(JState, JState)
            SCI_IJ = SMat(IState, JState)
            SCI_JI = SMat(JState, IState)

            if (abs(SCI_II) + abs(SCI_JJ) < abs(SCI_IJ) + abs(SCI_JI)) then
               ImportantState = .false.
               E_occ = T1%ElecStruc%PotEn(ioccstate)
               E_I = T1%ElecStruc%PotEn(IState)
               E_J = T1%ElecStruc%PotEn(JState)
               E_occ_old = T1%ElecStruc%OldPotEn(ioccstate)
               E_I_old = T1%ElecStruc%OldPotEn(IState)
               E_J_old = T1%ElecStruc%OldPotEn(JState)

               if (abs(E_I - E_occ) < gldMaxEDiff) ImportantState = .true.
               if (abs(E_J - E_occ) < gldMaxEDiff) ImportantState = .true.
               if (abs(E_I_old - E_occ_old) < gldMaxEDiff) ImportantState = .true.
               if (abs(E_J_old - E_occ_old) < gldMaxEDiff) ImportantState = .true.

               write (fmiOut, 1999)
               write (fmiOut, 2000)
               call T1%print_id()
1001           format('SCI_', 2i2, ':', f10.6, ' SCI_', 2i2, ':', f10.6)
               write (fmiOut, 1001) JState, JState, SCI_JJ, JState, IState, SCI_JI
               write (fmiOut, 1001) IState, JState, SCI_IJ, IState, IState, SCI_II
               write (fmiOut, 1999)

               if ((glzRejectAllStateFlip .or. ImportantState) .and. .not. T1%ESFlags%zIgnoreErrors) then
                  call FMS_RejectStep(.true.)
                  return
               end if
            end if
         end do
      end do

      if (allocated(T1%ElecStruc%ElecPhase)) then
         do IState = 1, T1%NumStates
            SCI_II = SMat(IState, IState)
            if (SCI_II < 0.0d0) then
               write (fmiOut, '("  Sign of CIVecs changed in state",i3)') IState
               T1%ElecStruc%ElecPhase(IState) = -T1%ElecStruc%ElecPhase(IState)
            end if
         end do
      end if
   end subroutine FMS_CheckOverlap
#endif

end module InterfaceeTModule
