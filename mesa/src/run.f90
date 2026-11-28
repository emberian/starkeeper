program run

   use run_star_support, only: do_read_star_job
   use run_star, only: do_run_star

   implicit none

   integer :: ierr
   character(len=256) :: inlist_fname

   ierr = 0
   if (command_argument_count() >= 1) then
      call get_command_argument(1, inlist_fname)
   else
      inlist_fname = 'inlist'
   end if

   call do_read_star_job(inlist_fname, ierr)
   if (ierr /= 0) stop 1

   call do_run_star(inlist_fname)

end program run
