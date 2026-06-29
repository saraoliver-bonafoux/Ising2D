program Ising_2D_EscapeTime 
! -----------------------------------------------------------------------------------------
! Description
! -----------------------------------------------------------------------------------------
! This program computes the mean escape time (tau) from a fully ordered state of the magnetization 
! of a two-dimensional Ising model on a square lattice with periodic boundary conditions.
!
! The system is driven by a spatially uniform, time-dependent magnetic field
!
! h(t) = hr(t) + Hbias,
!
! where hr(t) is a Gaussian random field with zero mean and variance 2D, and Hbias is a
! constant bias magnetic field. The random field is redrawn after every Monte Carlo step (MCS).
!
! At fixed temperature T and bias field Hbias, the program computes the mean escape time
! as a function of the noise intensity D. Starting from Dmin, D is increased in steps of 0.1
! up to Dmax. For each value of D, the escape time is averaged over R independent realizations.
!
! The escape time is defined as the first-passage time to cross m = 0 starting from
! the fully ordered state m = -N.
!
! -----------------------------------------------------------------------------------------
! Parameters
! -----------------------------------------------------------------------------------------
! - L         : linear lattice size
! - taumax    : maximum simulation time (in MCS) to avoid infinite trajectories
! - T         : temperature
! - Hbias     : bias magnetic field
! - Dmin, Dmax: field intensity range
! - R         : number of realizations per value of D
!
! -----------------------------------------------------------------------------------------
! Output
! -----------------------------------------------------------------------------------------
! A single output file containing three columns:
! D, mean(tau), std(tau)
!------------------------------------------------------------------------------------------
	implicit double precision(a-h,o-z)
	!!! Simulation parameters
	integer, parameter :: L = 100, N = L * L, taumax = 10**7, R = 10**3
	double precision, parameter :: T = 1.0, Hbias = 0.5d0, Dmin = 0.0, Dmax = 8.0
	!!! Variables and arrays
	integer :: s(N), n1(N), n2(N), n3(N), n4(N)
	double precision :: pm(-N:N)
	integer :: s0
	character(len=40) :: filename = "tauvsD_H05T10L100.txt"

	call dran_ini(12345) ! Initialization of the random number generator (program dranxor.f90, available in this repository)
	call cpu_time(t1)
	call neighbors(n1, n2, n3, n4, L) ! Build nearest-neighbor tables (periodic BCs)

  	T2 = 2.0d0 / T
  	dt = 1.0d0 / N ! Time increment per spin flip attempt (1 MCS = N updates)
    
	open(unit=10, file = filename, status='replace', action='write')
	  
  	! -----------------------------------------------------------------------------------------
	! Field intensity is increased from Dmin up to Dmax
	! -----------------------------------------------------------------------------------------
  	do D = Dmin, Dmax + 0.01, 0.1
  		print *, "###### D =", D
		sigma = dsqrt(2.0d0 * D) ! Standard deviation of the Gaussian random magnetic field
		! Accumulators for escape time statistics
		tau = 0.0d0  
		tau2 = 0.0d0 
		! -------------------------------------------------------------------------------------
		! Average over independent realizations
		! -------------------------------------------------------------------------------------
		do j = 1, R 
			if (mod(j,R/10).eq.0) print *, "j =", j ! Monitor the solution
			te = 0.0d0
			! Initialize the system in the fully ordered state (m = -N)
			s = -1 
			m0 = -N
			! -------------------------------------------------------------------------------------
			! Time evolution
			! -------------------------------------------------------------------------------------
			do k = 1, taumax 
				hr = sigma * dran_g() ! Gaussian random field (redrawn every MCS)
				do ijkl = 1, N
					i = i_dran(N) ! Randomly select a spin
					s0 = s(i)
					b = s(n1(i)) + s(n2(i)) + s(n3(i)) + s(n4(i)) + hr + Hbias ! Local field acting on spin i
					h = dran_u() * (1.0d0 + dexp(-b*T2)) ! dran_u(): float random number in the interval [0,1). (1.0d0 + dexp(-b*T2)): Inverse of P(si = +1).
					if (h.lt.1.0d0) then
						s(i)=1
					else
						s(i)=-1
					end if
					m = m0 + s(i) - s0 ! New value of the magnetization
					te = te + dt 
					if (m*m0.le.0) then ! Check whether the trajectory has crossed the barrier m = 0
						tau = tau + te
						tau2 = tau2 + te**2
						goto 100 ! Exit current realization
					end if
           			m0 = m
				end do   	
			end do
			! If no escape occurred in a time less than taumax
			print *, "Crossover not reached", j 
			tau = taumax 
			taustd = 0
			goto 200
100		end do
		! -------------------------------------------------------------------------------------
		! Compute statistics over realizations
		! -------------------------------------------------------------------------------------
		tau = tau/R
		tau2 = tau2/R
		taustd = sqrt((tau2-tau**2)/R)
		print *, "Mean escape time =", tau
200		write(10,*) D, tau, taustd
	end do
	
	call cpu_time(t2)
	print *, "Simulation time (s) =", t2 - t1
	
end program Ising_2D_EscapeTime

subroutine neighbors(n1, n2, n3, n4, L) ! Nearest neighbor connectivity in a square lattice with periodic boundary conditions
  dimension n1(L*L), n2(L*L), n3(L*L), n4(L*L)
  do ix = 1, L               
     do iy = 1, L
        i = (iy-1) * L + ix
        ix1 = ix + 1
        if (ix1.gt.L) ix1 = ix1 - L
        n1(i) = (iy-1) * L + ix1
        iy2 = iy + 1
        if (iy2.gt.L) iy2 = iy2 - L
        n2(i) = (iy2-1) * L + ix
        ix3 = ix - 1
        if (ix3.le.0) ix3 = ix3 + L
        n3(i) = (iy-1) * L + ix3
        iy4 = iy - 1
        if (iy4.le.0) iy4 = iy4 + L
        n4(i) = (iy4-1) * L + ix
     end do
  end do
end subroutine neighbors
