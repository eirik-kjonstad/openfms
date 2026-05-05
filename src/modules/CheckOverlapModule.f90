module CheckOverlapModule
   use GlobalModule, only: DefReal, DefInt, fmiOut, FMS_RejectStep, gldMaxEDiff, &
                           glzRejectAllStateFlip
   use TrajectoryModule, only: T_Trajectory
   implicit none
   private

   public :: FMS_CheckOverlap

contains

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

end module CheckOverlapModule
