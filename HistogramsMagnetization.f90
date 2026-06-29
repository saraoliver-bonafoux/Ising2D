program Ising_2D_ProbabilityDistribution 
! -----------------------------------------------------------------------------------------
! Description
! -----------------------------------------------------------------------------------------
! This program computes the stationary probability distribution of the magnetization, P(m), 
! of a two-dimensional Ising model on a square lattice with periodic boundary conditions.
!
! The system is driven by a spatially uniform, time-dependent magnetic field
!
! h(t) = hr(t) + Hbias,
!
! where hr(t) is a Gaussian random field with zero mean and variance 2D, and Hbias is a
! constant bias magnetic field. The random field is redrawn after every Monte Carlo step (MCS).
!
! Starting from Tmax, the temperature is decreased in steps of 0.1 down to Tmin.
! At each temperature, the stationary probability distribution P(m) is computed and saved.
!
! -----------------------------------------------------------------------------------------
! Parameters
! -----------------------------------------------------------------------------------------
! - L         : linear lattice size
! - M0        : number of thermalization Monte Carlo steps (MCS)
! - M1        : number of measurement MCS
! - D         : intensity of the random magnetic field
! - Hbias     : bias magnetic field
! - Tmin, Tmax: temperature range
!
! -----------------------------------------------------------------------------------------
! Output
! -----------------------------------------------------------------------------------------
! One file per temperature containing the stationary probability distribution P(m).
! Files are named "pm_T{T}.txt", where T is the temperature (e.g. "pm_T2.0.txt")
!------------------------------------------------------------------------------------------
	implicit double precision(a-h,o-z)
	!!! Simulation parameters
	integer, parameter :: L = 50, N = L * L, M0 = 10**4, M1 = 10**6
	double precision, parameter :: D = 0.1d0, Hbias = 0.05d0, Tmin = 2.0, Tmax = 4.5
	!!! Variables and arrays
	integer :: s(N), n1(N), n2(N), n3(N), n4(N)
	double precision :: pm(-N:N)
	integer :: s0
	character(len = 20) :: filename
	  
	call dran_ini(12345) ! Initialization of the random number generator (program dranxor.f90, available in this repository)
	call cpu_time(t1)
	call neighbors(n1, n2, n3, n4, L) ! Build nearest-neighbor tables (periodic BCs)

	sigma = dsqrt(2.0d0 * D) ! Standard deviation of the Gaussian random magnetic field

	!----------------------------------------------
	! Random initial configuration at high temperature
	!---------------------------------------------- 
	s = 1
	do i = 1, N
		if (dran_u().lt.0.5d0) s(i) = -1
	end do

	!----------------------------------------------
	! Temperature is decreased from Tmax down to Tmin
	!---------------------------------------------- 
	do T = Tmax, Tmin - 0.01, -0.1
	 	T2 = 2.0d0 / T
	 	print *, "###### T =", T
	 	!----------------------------------------------
		! Time evolution: M0 thermalization MCS + M1 measurement MCS
		!---------------------------------------------- 
		do k = 1, M0 + M1
			if (mod(k, M1/10).eq.0) print *, "k =", k ! Monitor the solution
			hr = sigma * dran_g() ! Gaussian random field (redrawn every MCS)
			do ijkl = 1, N
				i = i_dran(N) ! Randomly select a spin
				b = s(n1(i)) + s(n2(i)) + s(n3(i)) + s(n4(i)) + hr + Hbias ! Local field acting on spin i
				w = dran_u() * (1.0d0 + dexp(-b*T2)) ! dran_u(): float random number in the interval [0,1). (1.0d0 + dexp(-b*T2)): Inverse of P(si = +1).
				if (w.lt.1.0d0) then
					s(i) = 1
				else
					s(i) = -1
				end if
			end do
			if (k.gt.M0) then ! Accumulate magnetization histogram
				m = sum(s) 
				pm(m) = pm(m) + 1 
			end if
	 	end do

		!----------------------------------------------
		! Export probability distribution at temperature T
		!----------------------------------------------
	 	pm = pm / M1 ! Normalization
		write(filename, '("pm_T",F3.1,".txt")') T
    	open(unit = 1, file = filename, status = "replace")
	 	do m = -N, N, 2
	 		write(1,'(ES16.8, 1X, ES16.8)') dble(m)/N, pm(m)
	 	end do
	 	close(1)
	 	
	end do

	call cpu_time(t2)
	print *, "Simulation time (s) =", t2 - t1
end program Ising_2D_ProbabilityDistribution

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
