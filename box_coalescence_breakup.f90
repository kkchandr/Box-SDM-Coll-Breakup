program superdroplet_coalescence

  implicit none

  ! Declarations

  integer :: i,ij,k,idum,it,ii,iz,j,kkk,i_b,i_f
  integer :: num_sd,num_small,num_sd_temp,num_coll,num_t,num_sd_init,num_r,num_coll_temp
  integer :: num_sd_init_max
  parameter(num_sd_init_max=100000)  ! maximum number of initial superdroplets allowed in the model
  integer :: i_seed,n_seed
  integer, allocatable, dimension(:) :: seed_arr
  integer :: icoal,isamp,ikernel,iinit,ione_to_one,istep,imult,imixed,mult_small,mult_large
  integer, dimension(num_sd_init_max) :: itrue,temp,jpair
  ! collision-pair arrays: sized at runtime below, once num_sd_init and isamp are known
  ! (full sampling needs num_sd*(num_sd-1)/2 pairs and is regrown below when num_sd increases; linear sampling needs only num_sd/2)
  integer, allocatable, dimension(:) :: icoll,jcoll  !,temp_arr,rand_arr,icoll_temp,jcoll_temp
  real, allocatable, dimension(:) :: p_alpha
  integer :: num_coll_max
  real :: rad_small,rad_large,fraction_small_drops,enhance_factor
  real, dimension(num_sd_init_max) :: rad,expc,mass,orig_mass,rlow,rad_f,rad_b,vset
  integer, dimension(num_sd_init_max) :: mult
  integer :: numr_max
  parameter(numr_max=1000)  ! maximum number of realizations (need for DSD variance calculation)
  real :: randx,pi,dum,dum1,dum2,dum3
  real :: c1,c2,Eprime,Nprime
  real :: sum,sumsq,var,rmean
  real :: sumt10,sumsqt10,vart10,t10,sumluck,sumsqluck,varluck
  real :: k1,k2,dt,vt1,vt2,eff,vol,rho,dt_fix
  real, external :: fallspeed  ! terminal fallspeed (m/s) from drop radius (m), Beard (1976) fit
  real :: rmin,rmax,rr,dlr,n0,n0dum,mu,lambda,ravg,ntot
  real :: delr,delN
  real :: dummax,time
  real :: tluck
  integer :: iluck
  real :: multfac,dummult
  integer :: i5,id_sum
  integer :: maxmult
  real :: m0,m6,summ0,summ6,sumsqm0,sumsqm6,varm0,varm6
  logical :: t10flag
  real :: end_time, test_mass

  integer :: num_split,num_sd_old
  real, dimension(num_sd_init_max) :: mass_old,rad_old,mass_new
  integer, dimension(num_sd_init_max) :: mult_old,mult_new
  real :: mean_ker

  integer :: num_bins,num_outtimes,iouttime,sd_init_sc
  parameter(num_bins=60)  ! number of bin edges, number of bins is num_bins-1
  parameter(num_outtimes=1)  ! number of output times for DSD
  real, dimension(num_bins) :: mbin,rbin,rbin_mean
  real, dimension(num_bins,num_outtimes) :: mdsd_bin,mdsd_binx2
  real, dimension(num_bins,num_outtimes,numr_max) :: bin_data

  ! breakup variables
  real :: Ec, We, CKE, Sc, rain_rt
  integer ::  c_sd_f, n_invd, sd_ncol_p, sd_n1, sd_n2, br_count, coa_count
  real, parameter :: O_THRD = 1.0/3.0

  integer :: do_pr_s,do_pr_e,do_pr_int
  ! parameters for Hall kernel
  integer :: irr,iqq
  real :: sd_r1,sd_r2,rq,q,ek,p,sumr
  logical :: const_eff = .false.
  logical :: sd_breakup = .true.

  real :: ratcol(21), r0col(15), ecoll(15,21)
  data r0col /   6.0,  8.0, 10.0, 15.0,  20.0,  25.0,  30.0,  &
      40.0, 50.0, 60.0, 70.0, 100.0, 150.0, 200.0, &
      300.0 /
  data ratcol / 0.00, 0.050, 0.10, 0.150, 0.20, 0.250,        &
      0.30, 0.350, 0.40, 0.450, 0.50, 0.550,        &
      0.60, 0.650, 0.70, 0.750, 0.80, 0.850,        &
      0.90, 0.950, 1.00 /
  data ecoll /                                                      &
      0.0010,0.0010,0.0010,0.0010,0.0010,0.0010,0.0010,0.0010,0.0010,0.0010  &
      ,0.0010,0.0010,0.0010,0.0010,0.0010,0.0030,0.0030,0.0030,0.0040,0.0050  &
      ,0.0050,0.0050,0.0100,0.1000,0.0500,0.2000,0.5000,0.7700,0.8700,0.9700  &
      ,0.0070,0.0070,0.0070,0.0080,0.0090,0.0100,0.0100,0.0700,0.4000,0.4300  &
      ,0.5800,0.7900,0.9300,0.9600,1.0000,0.0090,0.0090,0.0090,0.0120,0.0150  &
      ,0.0100,0.0200,0.2800,0.6000,0.6400,0.7500,0.9100,0.9700,0.9800,1.0000  &
      ,0.0140,0.0140,0.0140,0.0150,0.0160,0.0300,0.0600,0.5000,0.7000,0.7700  &
      ,0.8400,0.9500,0.9700,1.0000,1.0000,0.0170,0.0170,0.0170,0.0200,0.0220  &
      ,0.0600,0.1000,0.6200,0.7800,0.8400,0.8800,0.9500,1.0000,1.0000,1.0000  &
      ,0.0300,0.0300,0.0240,0.0220,0.0320,0.0620,0.2000,0.6800,0.8300,0.8700  &
      ,0.9000,0.9500,1.0000,1.0000,1.0000,0.0250,0.0250,0.0250,0.0360,0.0430  &
      ,0.1300,0.2700,0.7400,0.8600,0.8900,0.9200,1.0000,1.0000,1.0000,1.0000  &
      ,0.0270,0.0270,0.0270,0.0400,0.0520,0.2000,0.4000,0.7800,0.8800,0.9000  &
      ,0.9400,1.0000,1.0000,1.0000,1.0000,0.0300,0.0300,0.0300,0.0470,0.0640  &
      ,0.2500,0.5000,0.8000,0.9000,0.9100,0.9500,1.0000,1.0000,1.0000,1.0000  &
      ,0.0400,0.0400,0.0330,0.0370,0.0680,0.2400,0.5500,0.8000,0.9000,0.9100  &
      ,0.9500,1.0000,1.0000,1.0000,1.0000,0.0350,0.0350,0.0350,0.0550,0.0790  &
      ,0.2900,0.5800,0.8000,0.9000,0.9100,0.9500,1.0000,1.0000,1.0000,1.0000  &
      ,0.0370,0.0370,0.0370,0.0620,0.0820,0.2900,0.5900,0.7800,0.9000,0.9100  &
      ,0.9500,1.0000,1.0000,1.0000,1.0000,0.0370,0.0370,0.0370,0.0600,0.0800  &
      ,0.2900,0.5800,0.7700,0.8900,0.9100,0.9500,1.0000,1.0000,1.0000,1.0000  &
      ,0.0370,0.0370,0.0370,0.0410,0.0750,0.2500,0.5400,0.7600,0.8800,0.9200  &
      ,0.9500,1.0000,1.0000,1.0000,1.0000,0.0370,0.0370,0.0370,0.0520,0.0670  &
      ,0.2500,0.5100,0.7700,0.8800,0.9300,0.9700,1.0000,1.0000,1.0000,1.0000  &
      ,0.0370,0.0370,0.0370,0.0470,0.0570,0.2500,0.4900,0.7700,0.8900,0.9500  &
      ,1.0000,1.0000,1.0000,1.0000,1.0000,0.0360,0.0360,0.0360,0.0420,0.0480  &
      ,0.2300,0.4700,0.7800,0.9200,1.0000,1.0200,1.0200,1.0200,1.0200,1.0200  &
      ,0.0400,0.0400,0.0350,0.0330,0.0400,0.1120,0.4500,0.7900,1.0100,1.0300  &
      ,1.0400,1.0400,1.0400,1.0400,1.0400,0.0330,0.0330,0.0330,0.0330,0.0330  &
      ,0.1190,0.4700,0.9500,1.3000,1.7000,2.3000,2.3000,2.3000,2.3000,2.3000  &
      ,0.0270,0.0270,0.0270,0.0270,0.0270,0.1250,0.5200,1.4000,2.3000,3.0000  &
      ,4.0000,4.0000,4.0000,4.0000,4.0000 /
  pi=3.14159
  !-------------------
  !..............................................
  ! Set parameters

  ! set up bin grid for analysis of DSD output (use mass doubling grid)
  mbin(1)=(1.e-6)**3*4./3.*pi*997.
  rbin(1)=(mbin(1)*3./(4.*pi*997.))**0.3333
  do i=2,num_bins
    mbin(i)=mbin(i-1)*2.
    rbin(i)=(mbin(i)*3./(4.*pi*997.))**0.3333
  end do
  rbin_mean(1)=rbin(1)/2.
  do i=2,num_bins
    rbin_mean(i)=(rbin(i-1)+rbin(i))/2.
  end do
  !.............................................

  ! set length of simulations
  end_time=7200.  ! time in sec
  !.............................................
  ! output main output file
  open(unit=10,file='output_test.dat',status='unknown')

  !..........................................................
  ! determine the initial DSD parameters
  ! assumes a single mode gamma DSD

  ! Each of i1..i5 below selects one option value from a fixed menu (mean radius,
  ! max radius, spectral shape, initial SD count, and setup/coalescence method,
  ! respectively). The if/else-if chains that used to make the selection have
  ! been collapsed to a direct assignment of the chosen value; the unused
  ! alternatives are kept as comments for reference.

  ! mean radius (i1 options: 15.e-6, 17.e-6, 200.e-6)
  ravg=15.e-6

  ! maximum radius (i2 options: 50.e-6, 40.e-6, 1000.e-6, 2600.e-6)
  rmax=2600.e-6

  ! spectral shape parameter (N' = N0*D^mu*exp(-lamda*D); i3 options: 0., 5., 10., 10.)
  mu=0.

  ! set total initial superdroplet number in the domain
  ! NOTE: the actual SD number may be slightly smaller than what is set below
  ! depending on the SD initialization (some SDs may be "unfilled")
  ! *****NOTE:: max allowed number is 100000 as set above
  ! i4 options: 33, 65, 129, 257, 513, 1025, 2049, 4097, 8193
  ! for one-to-one SDM use instead: 1000, 10000, or 100000
  num_sd_init = 129

  ! set option for setup and coalescence method:
  !   i5=1: standard stochastic SDM   -> icoal=0
  !   i5=2: AIM or LSAIM              -> icoal=2
  !   i5=3: deterministic SDM (dSDM)  -> icoal=4
  !   i5=4: AIM (full sampling)       -> icoal=2, isamp=0, num_r=1 (single realization)
  !   i5=5: (icoal=0, same as i5=1)
  !   i5=6: one-to-one AON            -> icoal=0, isamp=0, istep=0, ione_to_one=1, num_r=20
  ! selected: i5=1 (standard SDM); i5 is kept only to tag the output record below
  i5 = 1
  icoal = 0

  ! set option for full vs. linear sampling of SD pairs
  ! =0 full sampling (used for i5=4 and i5=6 above)
  ! =1 linear sampling (default for all other options)
  isamp = 1

  ! allocate collision-pair arrays to the exact size this run can need, now that
  ! num_sd_init and isamp are both fixed (breakup can create SDs, so for full sampling
  ! the arrays are regrown below whenever num_sd*(num_sd-1)/2 exceeds their size)
  if (isamp.eq.0) then
    num_coll_max = max(num_sd_init*(num_sd_init-1)/2, 1)  ! full sampling: all pairs
  else
    num_coll_max = num_sd_init_max/2 + 1  ! linear sampling: one pair per two SDs
  end if
  allocate(icoll(num_coll_max), jcoll(num_coll_max), p_alpha(num_coll_max))

  ! set option for collection kernel
  ! =0 fixed probability
  ! =1 Long's kernel
  ! =2 Hall's kernel
  ikernel = 2

  ! set option for DSD initialization
  ! =0 simple two-drop size DSD
  ! =1 initial gamma DSD similar to Dziekan and Pawlowska (2017)
  iinit = 1

  ! set option to use integer or fractional multiplicity
  ! =0 integer only
  ! =1 allow fractional multiplicity
  imult = 0

  ! set option for one-to-one SDM versus standard approach (Shima et al. 2009)
  ! =0 standard; =1 one-to-one SDM (used for i5=6)
  ione_to_one = 0

  ! set istep, to use adaptive dt substepping or allow multiple collisions
  ! =0 use dt substepping (NOTE: maximum time step set by dt below; also used for i5=6,
  !    since one-to-one SDM does not allow multiple collisions)
  ! =1 allow multiple collisions
  ! NOTE: dt is set below, this is either a fixed dt (allowing multiple collisions) or
  ! the maximum dt for adaptive time step
  istep = 1

  ! apply mixed method for coaolescence (old method for small mult, new method for large mult)
  ! =0 no
  ! =1 yes
  if (icoal.eq.3) then
    imixed=1
  else
    imixed=0
  end if
  ! imixed=0

  ! Enhancement factor for collection
  enhance_factor=1.

  ! maximum number of time steps
  num_t = 25000

  ! set number of realizations (number of individual runs, standard is 50; num_r=1 for
  ! i5=4 since AIM full-sampling is deterministic, num_r=20 for i5=6 one-to-one AON)
  num_r = 100

  ! set coalescence volume and air density
  ! vol=1.e8
  vol = 1.e8
  rho = 1.205
  ! initialize for mean and variance bin DSD output
  bin_data = 0.
  do i=1,num_bins
    do it=1,num_outtimes
      mdsd_bin(i,it)=0.
      mdsd_binx2(i,it)=0.
    end do
  end do

  !...............................................................................
  ! parameters for 2-size initial DSD

  ! Initial multiplicity of small droplet population (could be thought of as units
  ! of kg^-1, nbumber mixing ratio, though units are not relevant, only relative
  ! multiplities matter)
  mult_small = 1000
  ! Initial multiplicity of large droplet population
  mult_large = 100

  ! Initial radii of small and large drops (units of meters)
  rad_small = 12.e-6
  rad_large = 20.e-6

  ! Fraction of SDs in small mode
  fraction_small_drops=90./190.

  !..............................................................................
  ! parameters of gamma initial DSD (note, this is in terms of total number of drops, not concentration)
  ! N' = N0*D^mu*exp(-lambda*D)
  ntot=1.e8*vol
  lambda=(mu+1.)/ravg
  n0=ntot*lambda**(mu+1.)/gamma(mu+1.)

  !for a test with exponential rain psd similar to Straub et al. (2010)
  rain_rt = 54.0 !23.0 !rain rate (mm/h)
  lambda = 4.1e3*rain_rt**(-0.21) !m^-1
  n0 = 8.e6*vol ! multiplied by volume, check units
  ntot=n0/lambda
  ravg = 1.0/lambda

  ! for i5=6 (one-to-one SDM), vol would be adjusted for consistent drop concentration:
  !   vol = vol*real(num_sd_init)/ntot

  ! set mininum initial drop radius (meters), note rmax is set above
  ! rmin=30.e-6 KK: for breakup
  rmin=30.e-6

  !.............................................................................

  ! Time step (only relevant for probability, i.e. p_alpha)
  ! NOTE: if adaptive time step option is used, time step is reduced to keep probabilities <= 1.
  ! In this case, dt_fix sets the *maximum* time step for adaptive dt.
  dt_fix=1.

  ! Parameters for Long's kernel
  k1=4.5e4
  k2=3.e-4

  ! set random number seed
  i_seed = 10205

  call random_seed(size=n_seed)
  allocate(seed_arr(n_seed))
  seed_arr = i_seed + 37*(/(i,i=1,n_seed)/)
  call random_seed(put=seed_arr)

  sum=0.
  sumsq=0.
  sumt10=0.
  sumsqt10=0.
  sumluck=0.
  sumsqluck=0.
  summ0=0.
  sumsqm0=0.
  summ6=0.
  sumsqm6=0.
  !............................................
  ! initilize coal./breakup count
  coa_count = 0
  br_count = 0

  !.... big loop around realizations......................................................
  !.......................................................................................
  !.......................................................................................
  do iz=1,num_r

    rad(:) = 0.0
    mult(:) = 0
    expc(:) = 0.0
    mass(:) = 0.0
    vset(:) = 0.0
    itrue(:) = 0
    temp(:) = 0
    jpair(:) =0

    ! initialize DSD output time step counter
    iouttime=1

    ! call a sequence of random numbers to start (numbers are not used, this is simply an
    ! easy way to shift the random number sequence if needed)
    do i=1,10
      call random_number(randx)
    end do

    !...................................................................................
    ! Initialize superdroplets

    num_sd=num_sd_init  ! set SD number to initial number

    !.............................................
    ! available buffer at the beginning
    n_invd = num_sd_init_max - num_sd
    c_sd_f = 0

    ! Initialize multiplicity and size

    !.................................................
    if (iinit.eq.0) then
      ! Consider only two initial drop sizes (12 and 20 micron radius)

      num_small = nint(fraction_small_drops*real(num_sd))

      do i=1,num_small
        mult(i)=mult_small
        rad(i)=rad_small
        mass(i)=4./3.*pi*997.*rad(i)**3.0
        expc(i)=0.  ! not used
      end do
      do i=num_small+1,num_sd
        mult(i)=mult_large
        rad(i)=rad_large
        mass(i)=4./3.*pi*997.*rad(i)**3.0
        expc(i)=0.  ! not used
      end do

    else if (iinit.eq.1) then
      !........................................................................
      ! initialize SDs for the gamma DSD
      ! Initialize similar to Dziekan and Pawlowska (2017)

      !.......................
      ! this section only for the standard SDM configuration (not one-to-one)
      if (ione_to_one.eq.0) then
        ! bin distribution, then assign multiplicity
        ! set up bins

        ! initialize total drop number
        dum=0.

        ! set log-spaced bins
        dlr=(log(rmax)-log(rmin))/real(num_sd-1)
        ! set linear bins
        !   dlr=(rmax-rmin)/real(num_sd-1)

        sd_init_sc = 1  ! 1 for initialization similar to SDM (Shima et al., 2009)

        if(sd_init_sc .eq. 1) then
          ii=1

          do i=1,num_sd
            call random_number(rr)

            rr=exp(log(rmin)+rr*(log(rmax)-log(rmin)))  ! initial radius
            rad(i) = rr
            mass(i)=4./3.*pi*997.*rad(i)**3.0  ! initial mass

            dum1=1.7*n0*rad(i)*rad(i)**mu*exp(-2.0*lambda*rad(i))*dlr
            ! if mult > 1 then poulate bins
            !         if (dum1.ge.1.) then
            ! apply minimum multiplicity within a bin (currently set to 1)
            dum2=1.

            if (nint(dum1).ge.nint(dum2)) then
              mult(ii)=nint(dum1)
              rad(ii)=rr
              mass(ii)=4./3.*pi*997.*rad(ii)**3.0
              expc(ii)=0.

              ! print*,ii,rad(ii),mult(ii)
              dum=dum+real(mult(ii))
              ii=ii+1
            end if

            !      print*,rad(i),mass(i),mult(i),dum
          enddo
        else
          ! Initialize similar to Dziekan and Pawlowska (2017)
          rr=rmin
          ii=1

          do i=1,num_sd
            rad(i)=rr  ! initial radius
            mass(i)=4./3.*pi*997.*rad(i)**3.0  ! initial mass

            if (i.eq.1) then
              ! populate first bin with radius spacing from 0 to rad(1)
              mult(i)=nint(n0*rad(i)**mu*exp(-lambda*rad(i))*rad(i))
            else if (i.ge.2) then
              dum1=n0*rad(i)**mu*exp(-lambda*rad(i))*(rad(i)-rad(i-1))
              ! if mult > 1 then poulate bins
              !         if (dum1.ge.1.) then
              ! apply minimum multiplicity within a bin (currently set to 1)
              dum2=1.
              if (dum1.ge.dum2) then
                mult(ii)=nint(dum1)
                rad(ii)=rr
                mass(ii)=4./3.*pi*997.*rad(i)**3.0
                expc(ii)=0.
                if (imult.eq.0) then
                  ! take nearest integer for mutiplicity
                  !               mult(ii)=real(nint(mult(ii)))
                  mult(ii)=nint((real(mult(ii))/dum2)*dum2)
                end if
                !            print*,ii,rad(ii),mult(ii)
                dum=dum+real(mult(ii))
                ii=ii+1
              end if
            end if
            ! log bins
            rr=exp(log(rr)+dlr)
            ! linear bins
            !      rr=rr+dlr

            !      print*,rad(i),mass(i),mult(i)
          end do
        endif

        ! adjust number of SDs if needed (if some bins are unfilled)
        num_sd=ii-1
        !   print*,'num_sd',num_sd

        ! now adjust mult to give total multiplicity summed over all SDs consistent with ntot
        dum=ntot/dum
        do i=1,num_sd
          mult(i)=nint(real(mult(i))*dum)
          !      print*,i,rad(i),mult(i)
        end do

        !............................................
      else if (ione_to_one.eq.1) then

        ! initialize one-to-one SDM setup

        ! set up one-to-one SDM
        ! sample at increasing radii such that delta N of DSD = 1

        ! adjust n0 to give ntot consistent with num_sd
        n0dum = n0*num_sd/ntot

        ! empirically adjust n0 further to account for truncation of gamma (rather
        ! than calculating incomplete gamma). Depends on mu (i3 options: 1000./845.,
        ! 1000./957., 1000./991. for the three default mu values above) ***if mu
        ! values are changed from the default values above this must be modified********
        ! this is not exact and depends on num_sd, but is very close for all values of num_sd
        n0dum = n0dum*1000./845.

        ! set initial radius to mode radius
        rr=mu/lambda

        ! for mu=0 set initial radius to rmin
        if (mu.lt.1.e-10) then
          rr=rmin
        end if

        i_f=num_sd

        ! first work to larger sizes
        delN=1.
        do i=1,num_sd
          rad_f(i)=rr
          delr=delN/(n0dum*rr**mu*exp(-lambda*rr))
          !         print*,i,rad_f(i),(n0dum*rr**mu*exp(-lambda*rr))*delr
          rr=rr+delr
          if (rr.gt.rmax) then
            i_f=i
            goto 567
          end if
        end do
        567 continue

        ! set initial radius to mode radius
        i_b=0
        rr=mu/lambda

        if (rr.ge.1.e-6) then  ! only calculate if mode radius > 0
          do i=1,num_sd
            delr=delN/(n0dum*rr**mu*exp(-lambda*rr))
            if (i.ge.2) rad_b(i-1)=rr
            !         print*,i,rad_b(i-1),(n0dum*rr**mu*exp(-lambda*rr))*delr
            rr=rr-delr
            if (rr.lt.rmin) then
              i_b=i-1
              goto 577
            end if
          end do
          577   continue
        end if

        ! now glue together sections
        k=1
        if (i_b.ge.1) then
          do i=i_b,1,-1
            rad(k)=rad_b(i)
            k=k+1
          end do
        end if

        do i=1,i_f
          rad(k)=rad_f(i)
          k=k+1
        end do

        k=i_f+i_b
        num_sd=i_f+i_b
        do i=1,k
          mass(i)=4./3.*pi*997.*rad(i)**3.0
          mult(i)=1
          if (rad(i).gt.rmax) then
            num_sd=i-1
            goto 876
          end if
        end do
        876 continue

        !      do i=1,num_sd
        !         print*,i,rad(i)
        !      end do

      end if  !ione_to_one

    end if  ! DSD initialization method

    n_invd = num_sd_init_max - num_sd

    !...................................................................................
    !...................................................................................
    !...................................................................................
    ! Start main time loop for coalescence

    time=0.  ! initialize time
    iluck=0  ! initialize for time of lucky drops
    ! initialize flag for calculating t10 (time for 10% of total mass to occur in rain-sized drops)
    ! this ends simulation when t10 occurs (exits time loop)
    t10flag=.false.
    ! initialize t10 to end time
    t10=end_time

    do it=1,num_t

      if(it.eq.1) then
        test_mass = 0.
        do id_sum=1,num_sd
          test_mass=test_mass+mass(id_sum)*real(mult(id_sum))
        enddo
        !    print*, 'test-------input mass', test_mass
      endif
      !.................................................

      if (isamp.eq.0) then
        ! full sampling.....sample every drop pair

        if (num_sd*(num_sd-1)/2 > size(icoll)) then
          deallocate(icoll,jcoll,p_alpha)
          num_coll_max = num_sd*(num_sd-1)/2
          allocate(icoll(num_coll_max), jcoll(num_coll_max), p_alpha(num_coll_max))
        end if

        ij=1  ! initialize collision pair counter

        do i=1,num_sd
          ! bottom up
          do k=i+1,num_sd
            ! top down (to test robustness)
            !       do k=num_sd,i+1,-1
            icoll(ij)=i
            jcoll(ij)=k
            !          print*,ij,i,k,rad(icoll(ij)),rad(jcoll(ij))
            ij=ij+1
          end do
        end do

        num_coll=ij-1

        !............
        ! now randomly order collision pairs in the array

        ! NOTE: skip reordering, this is very expensive
        ! tests with small SD number indicate this is not important anyway (at least, at 1 sec dt)

        !    do i=1,num_coll
        !       temp_arr(i)=i
        !       icoll_temp(i)=icoll(i)
        !       jcoll_temp(i)=jcoll(i)
        !    end do
        !    num_coll_temp=num_coll

        !    do i=1,num_coll

        !       call random_number(randx) ! draw random number between 0 and 1
        !       idum=nint(1.+randx*real(num_coll_temp-1))
        !       rand_arr(i)=temp_arr(idum)

        ! now thin array by taking out j from the array
        !       do k=idum,num_coll_temp
        !          temp_arr(k)=temp_arr(k+1)
        !       end do
        !       num_coll_temp=num_coll_temp-1
        !    end do

        ! now set collision pairs for this array

        !    do ij=1,num_coll
        !       icoll(ij)=icoll_temp(rand_arr(ij))
        !       jcoll(ij)=jcoll_temp(rand_arr(ij))
        !    end do

        !...............................................................
      else if (isamp.eq.1) then
        !...................................
        ! apply linear sub-sampling of collision pairs
        ! first linearly sub-sample SD pairs

        num_sd_temp=num_sd  ! set number to all SDs

        do i=1,num_sd
          itrue(i)=0
          temp(i)=i  ! initialize temporary array that will thinned during sampling
        end do

        ij=0  ! initialize collision pair counter

        if(mod(it,2) .eq. 0) then
          do_pr_s=num_sd
          do_pr_e=1
          do_pr_int=-1
        else
          do_pr_s=1
          do_pr_e=num_sd
          do_pr_int=1
        endif

        do i=do_pr_s,do_pr_e,do_pr_int

          if (itrue(i).eq.0) then  ! =0 if ith SD not yet sampled, =1 if it has been sampled

            ! thin array by taking ith SD out of the temp array, shifting all array indices down one
            if(mod(it,2) .ne. 0) then
              do k=1,num_sd_temp
                temp(k)=temp(k+1)
              end do
            endif
            num_sd_temp=num_sd_temp-1  ! subtract one from array size

            call random_number(randx)  ! draw random number between 0 and 1

            ! NOTE: 1 to num_sd_temp is the number of unsampled SDs remaining, we take
            ! a random number over this range. check to make sure this rounds down and
            ! up, facor of 1+ and -1 is to avoid sampling 0
            idum=nint(1.+randx*real(num_sd_temp-1))
            ! set j of the pair based on the index idum of the temp array
            ! temp is the array of the remaining unsampled SD identification number
            jpair(i)=temp(idum)

            !       print*,i,idum,temp(idum),jpair(i),num_sd_temp,num_sd

            ! now thin array by taking out j from the array, shifting the temp array
            ! down one index starting from idum (the randomly sampled index)
            do k=idum,num_sd_temp
              temp(k)=temp(k+1)
            end do
            num_sd_temp=num_sd_temp-1  ! subtract one from array size

            ! not necessary, but added here for transparency
            itrue(i)=1  ! set flag to indicate this SD has been sampled
            itrue(jpair(i))=1  ! set flag to indicate this SD has been sampled

            ij=ij+1  ! update SD pair counter (incremented before use: ij starts at 0,
                     ! so the first stored pair must land at index 1, not 0)

            ! store i,j for SD pair
            icoll(ij)=i
            jcoll(ij)=jpair(i)

            !       print*,i,jpair(i),ij

            ! standard linear sampling
            if (ij .ge. int(real(num_sd)/2.)) then
              goto 121
            end if

          end if  ! itrue (i)=0

        end do

        121 continue

        ! total number of collision pairs (should be = num_sd/2 for even num_sd or
        ! (num_sd-1)/2 for odd)
        num_coll=ij

      end if  ! full or linear sampling

      !    print*,'number of sampled collision pairs',num_coll

      ! set temp array to mass at start of time step
      do i=1,num_sd
        orig_mass(i)=mass(i)
      end do

      ! get maximum mult for imixed coal approach
      maxmult=0
      do i=1,num_sd
        if (mult(i).gt.maxmult) maxmult=mult(i)
      end do

      !...................................
      ! loop over sub-sampled collision pairs to get probabilities

      ! initialize variable for adaptive time step
      dummax=-1.e6

      dt=dt_fix

      ! loop around collision pairs
      do ij=1,num_coll

        ! get collision probabilities over dt, scaled to account for linear sub-sampling
        ! First, if needed swap so that the SD with larger mass is always i and smaller mass is always j
        ! This is not needed for one-to-one SDM
        if (ione_to_one.eq.0) then
          if (mass(icoll(ij)).lt.mass(jcoll(ij))) then
            idum=icoll(ij)
            icoll(ij)=jcoll(ij)
            jcoll(ij)=idum
          end if
        end if
        !..................................

        if (ikernel.eq.0) then

          ! use constant probability
          p_alpha(ij) = 0.002  ! ker(rad(icoll(ij)),rad(jcoll(ij)))

          ! get drop velocities (m/s)
          vt1 = fallspeed(rad(icoll(ij)))
          vt2 = fallspeed(rad(jcoll(ij)))
          !...........................................................................
        else if (ikernel.eq.1) then

          ! use Long's kernel
          dum1=max(rad(icoll(ij)),rad(jcoll(ij)))*1.e2  ! m to cm
          dum2=min(rad(icoll(ij)),rad(jcoll(ij)))*1.e2  ! m to cm

          if (max(rad(icoll(ij)),rad(jcoll(ij))).lt.50.e-6) then
            eff=max(0.,k1*dum1**2*(1.-k2/dum2))
          else
            eff=1.
          end if

          ! get drop velocities (m/s)
          vt1 = fallspeed(rad(icoll(ij)))
          vt2 = fallspeed(rad(jcoll(ij)))

          p_alpha(ij)=eff/vol*pi*(rad(icoll(ij))+rad(jcoll(ij)))**2*abs(vt1-vt2)*dt*enhance_factor

          p_alpha(ij)=p_alpha(ij)*real(max(mult(icoll(ij)),mult(jcoll(ij))))

          !......................................................................
          ! Hall kernel (from SDM code)
        else if (ikernel.eq.2) then

          sd_r1=max(rad(icoll(ij)),rad(jcoll(ij)))  ! radius of larger SD (units of m)
          sd_r2=min(rad(icoll(ij)),rad(jcoll(ij)))  ! radius of smaller SD (units of m)

          rq    = sd_r2 / sd_r1
          sd_r1 = sd_r1 * 1.e6  !! [m] => [micro-m]
          sd_r2 = sd_r2 * 1.e6  !! [m] => [micro-m]

          if(const_eff) then
            p_alpha(ij) = 1.0  !! const. col. eff of unity
          else
            !! Get index of the array {r0,rat}.

            if( sd_r1 <= r0col(1) ) then
              irr = 1
            else if( sd_r1 <= r0col(2) ) then
              irr = 2
            else if( sd_r1 <= r0col(3) ) then
              irr = 3
            else if( sd_r1 <= r0col(4) ) then
              irr = 4
            else if( sd_r1 <= r0col(5) ) then
              irr = 5
            else if( sd_r1 <= r0col(6) ) then
              irr = 6
            else if( sd_r1 <= r0col(7) ) then
              irr = 7
            else if( sd_r1 <= r0col(8) ) then
              irr = 8
            else if( sd_r1 <= r0col(9) ) then
              irr = 9
            else if( sd_r1 <= r0col(10) ) then
              irr = 10
            else if( sd_r1 <= r0col(11) ) then
              irr = 11
            else if( sd_r1 <= r0col(12) ) then
              irr = 12
            else if( sd_r1 <= r0col(13) ) then
              irr = 13
            else if( sd_r1 <= r0col(14) ) then
              irr = 14
            else if( sd_r1 <= r0col(15) ) then
              irr = 15
            else
              irr = 16
            end if

            if( rq <= ratcol(2) ) then
              iqq = 2
            else if( rq <= ratcol(3) ) then
              iqq = 3
            else if( rq <= ratcol(4) ) then
              iqq = 4
            else if( rq <= ratcol(5) ) then
              iqq = 5
            else if( rq <= ratcol(6) ) then
              iqq = 6
            else if( rq <= ratcol(7) ) then
              iqq = 7
            else if( rq <= ratcol(8) ) then
              iqq = 8
            else if( rq <= ratcol(9) ) then
              iqq = 9
            else if( rq <= ratcol(10) ) then
              iqq = 10
            else if( rq <= ratcol(11) ) then
              iqq = 11
            else if( rq <= ratcol(12) ) then
              iqq = 12
            else if( rq <= ratcol(13) ) then
              iqq = 13
            else if( rq <= ratcol(14) ) then
              iqq = 14
            else if( rq <= ratcol(15) ) then
              iqq = 15
            else if( rq <= ratcol(16) ) then
              iqq = 16
            else if( rq <= ratcol(17) ) then
              iqq = 17
            else if( rq <= ratcol(18) ) then
              iqq = 18
            else if( rq <= ratcol(19) ) then
              iqq = 19
            else if( rq <= ratcol(20) ) then
              iqq = 20
            else
              iqq = 21
            end if

            if( irr>=16 ) then

              q  = (rq-ratcol(iqq-1)) / (ratcol(iqq)-ratcol(iqq-1))
              ek = (1.0-q)*ecoll(15,iqq-1) + q*ecoll(15,iqq)

              p_alpha(ij) = min( ek, 1.0 )

            else if( irr>=2 .and. irr<16 ) then

              p = (sd_r1-r0col(irr-1))/(r0col(irr)-r0col(irr-1))
              q = (rq-ratcol(iqq-1))/(ratcol(iqq)-ratcol(iqq-1))

              p_alpha(ij) = (1.0-p)*(1.0-q)*ecoll(irr-1,iqq-1)     &
                  + p*(1.0-q)*ecoll(irr,iqq-1)              &
                  + q*(1.0-p)*ecoll(irr-1,iqq)              &
                  + p*q*ecoll(irr,iqq)

            else

              q = (rq-ratcol(iqq-1))/(ratcol(iqq)-ratcol(iqq-1))

              p_alpha(ij) = (1.0-q)*ecoll(1,iqq-1) + q*ecoll(1,iqq)

            end if

          endif  !! const eff vs. table

          !             print*, sd_r1, sd_r2, p_alpha(ij)

          sd_r1 = sd_r1 * 1.e-6  !! [micro-m] => [m]
          sd_r2 = sd_r2 * 1.e-6  !! [micro-m] => [m]

          ! get fallspeed difference
          ! get drop velocities (m/s)
          vt1 = fallspeed(sd_r1)
          vt2 = fallspeed(sd_r2)

          !! Get collision probability
          sumr = sd_r1 + sd_r2
          p_alpha(ij) = p_alpha(ij) * pi * (sumr*sumr)
          ! need to multiply probability by fallspeed difference and enhancement factor
          p_alpha(ij) = p_alpha(ij)*abs(vt1-vt2)*enhance_factor
          ! need to divide by vol and multiply by max(mult(icoll(ij)),mult(jcoll(ij))) and dt
          p_alpha(ij) = p_alpha(ij)*real(max(mult(icoll(ij)),mult(jcoll(ij))))*dt/vol
        end if  ! ikernel

        vset(icoll(ij)) = vt1
        vset(jcoll(ij)) = vt2
        !..........................................................................................

        ! now scale p_alpha to account for linear sub-sampling
        if (isamp.eq.1) then
          ! adjust appropriately if num_sd is even or odd (bug fix from Shin-Ichiro)
          ! this correctly accounts for difference between full drop pair number
          ! and linearly sampled number
          if (mod(num_sd,2).eq.0) then
            p_alpha(ij) = real(num_sd-1)*p_alpha(ij)
          else
            p_alpha(ij) = real(num_sd)*p_alpha(ij)
          end if
        end if

        ! determine adaptive time step so p_alpha <= 1
        if (istep.eq.0) then
          if (p_alpha(ij).gt.dummax) dummax=p_alpha(ij)
        end if

      end do  ! loop around collision pairs

      !..........................................................................................

      ! modify time step so max probability = 1 if multiple coalescence is *not* used
      if (istep.eq.0) then
        ! limit maximum dt to dt_fix
        dummax=max(1.,dummax)
        dt=dt/dummax
        ! uncomment to not limit max dt to dt_fix
        !          dt=min(dt/dummax,dt_fix)
      else if (istep.eq.1) then
        dt=dt_fix
        dummax=1.
      end if

      ! main loop around coalescence calculations
      !..........................................................................................

      do ij=1,num_coll

        ! adjust probabilities to account for reduced dt for adaptive time step
        if (istep.eq.0) then
          p_alpha(ij)=p_alpha(ij)/dummax
        end if

        ! no collision of SDs with the same mass in previous time step
        if (abs(orig_mass(icoll(ij))-orig_mass(jcoll(ij))).ge.1.e-20) then

          ! make sure mult > 0 for both i,j (updated later to remove SDs when mult = 0)
          if (mult(icoll(ij)).gt.0.and.mult(jcoll(ij)).gt.0) then

            !......................................................................................
            !......................................................................................
            ! standard SDM option (all-or-nothing)

            if (icoal.eq.0) then

              call random_number(randx)

              ! when random number < p_alpha then collisions are realized
              multfac=0.
              if (istep.eq.1) then  ! account for multiple collisions
                if (randx.lt.p_alpha(ij)-real(int(p_alpha(ij)))) then
                  multfac=real(int(p_alpha(ij)*0.999999999)+1)
                else
                  multfac=real(int(p_alpha(ij)*0.999999999))
                end if
              else if (istep.eq.0) then
                if (randx.lt.p_alpha(ij)) then
                  multfac=1.
                else
                  multfac=0.
                end if
              end if  ! istep

              if (multfac.gt.1.e-20) then

                if(mult(icoll(ij)) > mult(jcoll(ij))) then
                  sd_n1 = mult(icoll(ij))
                  sd_r1 = rad(icoll(ij))
                  sd_n2 = mult(jcoll(ij))
                  sd_r2 = rad(jcoll(ij))
                  vt1 = vset(icoll(ij))
                  vt2 = vset(jcoll(ij))
                else
                  sd_n1 = mult(jcoll(ij))
                  sd_r1 = rad(jcoll(ij))
                  sd_n2 = mult(icoll(ij))
                  sd_r2 = rad(icoll(ij))
                  vt1 = vset(jcoll(ij))
                  vt2 = vset(icoll(ij))
                endif

                ! coalescence efficiency cal.
                if(sd_breakup) then
                  CKE = pi/12.0*1.e3*8.0*(sd_r1**3.0*sd_r2**3.0)/(sd_r1**3.0+sd_r2**3.0)*(vt1-vt2)**2.0
                  Sc = 4.0*pi*0.0742*(sd_r1**3.0+sd_r2**3.0)**(2.0/3.0)
                  We = CKE/Sc  ! at 10C (Straub et al. 2010)
                  if(max(sd_r1,sd_r2) >= 9.0e-4)then
                    Ec = exp(-1.15*We)
                  else
                    Ec = 1.0
                  endif
                else
                  Ec = 1.0
                endif
                call random_number(randx)

                if(randx <= Ec ) then  ! coalescence or breakup
                  !.................................................................................
                  if (mult(icoll(ij)).lt.mult(jcoll(ij))) then

                    ! limit to make sure more drops do not get collected than are present
                    multfac=min(multfac,real(mult(jcoll(ij)))/real(mult(icoll(ij))))

                    ! increase in mass of i by collection of j
                    mass(icoll(ij))=mass(icoll(ij))+mass(jcoll(ij))*multfac

                    ! rediagnose radius
                    rad(icoll(ij))=(3./(4.*pi*997.)*mass(icoll(ij)))**O_THRD

                    ! adjust multiplicity of j for loss of drops by collection
                    mult(jcoll(ij))=nint(real(mult(jcoll(ij)))-real(mult(icoll(ij)))*multfac)
                    if (mult(jcoll(ij)).eq.0) then
                      mult(jcoll(ij))=nint(real(mult(icoll(ij)))/2.0)
                      mult(icoll(ij))=mult(icoll(ij))-mult(jcoll(ij))
                      rad(jcoll(ij))=rad(icoll(ij))
                      mass(jcoll(ij))=mass(icoll(ij))
                    end if

                  else if (mult(icoll(ij)).ge.mult(jcoll(ij))) then

                    ! limit to make sure more drops do not get collected than are present
                    multfac=min(multfac,real(mult(icoll(ij)))/real(mult(jcoll(ij))))

                    ! jth SD becomes collector, update its mass
                    ! note that this will change ordering of mass i > mass j, but that won't
                    ! matter for SDM
                    mass(jcoll(ij))=mass(jcoll(ij))+mass(icoll(ij))*multfac
                    ! ith SD mass does not change, since leftover of i not coalesced
                    ! rediagnose radius
                    rad(jcoll(ij))=(3./(4.*pi*997.)*mass(jcoll(ij)))**O_THRD

                    ! adjust multiplicity of i for loss of drops to coalescence in j
                    mult(icoll(ij))=nint(real(mult(icoll(ij)))-real(mult(jcoll(ij)))*multfac)
                    if (mult(icoll(ij)).eq.0) then
                      mult(icoll(ij))=nint(real(mult(jcoll(ij)))/2.0)
                      mult(jcoll(ij))=mult(jcoll(ij))-mult(icoll(ij))
                      rad(icoll(ij))=rad(jcoll(ij))
                      mass(icoll(ij))=mass(jcoll(ij))
                    end if

                  end if  ! multiplicity of i vs. j

                  coa_count = coa_count + 1  ! coalescence count
                else
                  call random_number(randx)

                  if (mult(icoll(ij)) > mult(jcoll(ij))) then
                    sd_ncol_p = int( min(multfac, real(mult(icoll(ij)))/real(mult(jcoll(ij)))) )
                  else
                    sd_ncol_p = int( min(multfac, real(mult(jcoll(ij)))/real(mult(icoll(ij)))) )
                  endif


                  if(sd_ncol_p >0)then
                    call sdm_outcome_droplet_breakup(icoll(ij),jcoll(ij),sd_r1,sd_r2,&
                        sd_ncol_p,sd_n1,sd_n2,vt1,vt2,&
                        c_sd_f,num_sd_init_max,num_sd,num_sd_init,&
                        rad,mult,n_invd,randx,mass)
                    br_count = br_count + 1  ! beakup count

                  endif

                  !merge small drops if buffer crosses a set threshold (not used; suppresses the left tail)
                  !if(n_invd < 10000) then
                    !call merge_sd(rad,mult,mass,num_sd_init_max,num_sd,n_invd)
                  !endif

                endif  ! breakup option

              end if  ! multfac > 0, collisions are realized
              !......................................................................................

            else if (icoal.eq.2.or.icoal.eq.4) then
              ! apply deterministic method (AIM, LSAIM, or dSDM)
              ! note this works for istep=0 or istep=1
              multfac=p_alpha(ij)

              if (mult(jcoll(ij)).ge.mult(icoll(ij))) then

                ! limit to make sure more drops do not get collected than present
                multfac=min(multfac,real(mult(jcoll(ij)))/real(mult(icoll(ij))))

                mass(icoll(ij))=mass(icoll(ij))+multfac*mass(jcoll(ij))
                rad(icoll(ij))=(3./(4.*pi*997.)*mass(icoll(ij)))**O_THRD
                mult(jcoll(ij))=mult(jcoll(ij))-nint(multfac*real(mult(icoll(ij))))
              else  ! mult i > mult j

                ! for AIM or LSAIM
                if (icoal.eq.2) then

                  multfac=min(multfac,1.)  ! limit to make sure more drops do not get collected than present
                  ! consistency with Eqs. 25-26 in Unterstrasser et al. 2017
                  multfac=multfac*real(mult(jcoll(ij)))/real(mult(icoll(ij)))
                  mass(icoll(ij))=mass(icoll(ij))+multfac*mass(jcoll(ij))
                  rad(icoll(ij))=(3./(4.*pi*997.)*mass(icoll(ij)))**O_THRD
                  mult(jcoll(ij))=mult(jcoll(ij))-nint(multfac*real(mult(icoll(ij))))
                  !.................................................
                  ! for dSDM
                else if (icoal.eq.4) then

                  ! limit to make sure more drops do not get collected than present
                  multfac=min(multfac,real(mult(icoll(ij)))/real(mult(jcoll(ij))))

                  ! now update mass of the jcoll SD
                  mass(jcoll(ij))=mass(jcoll(ij))+multfac*mass(icoll(ij))
                  ! re-diagnose radius ofjcoll SD from mass
                  rad(jcoll(ij))=(3./(4.*pi*997.)*mass(jcoll(ij)))**O_THRD
                  ! now update multiplicity of the icoll SD by removing the drops collected
                  mult(icoll(ij))=mult(icoll(ij))-nint(multfac*real(mult(jcoll(ij))))
                end if  ! icoal = 2 or 4
                !.................................................

              end if  ! mult j > mult i

            end if  ! option for coalescence, = 0 for standard, =1 for new approach

          end if  ! make sure mult > 0 for both i, j

        end if  ! SD pair i,j has different mass thus collisions are allowed

      end do  ! loop over collision pairs

      ! End of coalescence calculations
      !....................................................
      !....................................................
      !....................................................

      ! Remove SDs with mult = 0
      k=0
      do i=1,num_sd
        if (mult(i).gt.0) then
          k=k+1
          if (k.ne.i) then
            mass(k)=mass(i)
            rad(k)=rad(i)
            mult(k)=mult(i)
            expc(k)=expc(i)
          end if
        end if
      end do
      idum=k

      ! set attributes of empty SDs at the end of array to 0
      if (num_sd.gt.idum) then
        do i=num_sd,idum+1,-1
          mass(i)=0.
          rad(i)=0.
          mult(i)=0
          expc(i)=0.
        end do
      end if

      num_sd=idum
      n_invd=num_sd_init_max-num_sd

      ! update time
      time=time+dt

      !    print*,'time',time
      if(time.ge.end_time)then
        test_mass = 0.
        do id_sum=1,num_sd
          test_mass=test_mass+mass(id_sum)*real(mult(id_sum))
        enddo
        !     print*, 'test-------output mass', test_mass
      endif

      !..............................................................................
      ! calculate diagnostics
      dum=0.
      dum1=0.
      dum2=0.
      dum3=0.
      m0=0.
      m6=0.
      do i=1,num_sd

        if (mult(i).lt.0) then
          mass(i)=0.
          rad(i)=0.
        end if

        if (rad(i).gt.dum1) dum1=rad(i)  ! find max drop radius

        m0=m0+real(mult(i))
        m6=m6+rad(i)**6*real(mult(i))

        !       dum=dum+mass(i)*mult(i)
        !       if (rad(i).ge.50.e-6) then
        !          dum2=dum2+mass(i)*mult(i)
        !          if (iluck.eq.0) then
        !             tluck=time
        !             iluck=1
        !          end if
        !       end if

      end do

      if (t10flag) then
        if (dum2/dum.ge.0.1) then
          t10=time
          goto 555
        end if
      end if

      ! exit loop if at end_time

      if (time.ge.end_time) then
        goto 555
      end if

    end do  ! main loop over time
    !.............................................................................
    !.............................................................................
    !.............................................................................

    555 continue

    ! Calculate ensemble statistics

    ! DSD output
    ! update for mean DSD at end the end time for this realization
    ! if (time.ge.end_time) then
    do i=1,num_bins-1
      do j=1,num_sd
        if ((rad(j).ge.rbin(i)).and.(rad(j).lt.rbin(i+1))) then
          !          mdsd_bin(i,iouttime)=mdsd_bin(i,iouttime)+real(mult(j))  ! ensemble mean DSD
          !          bin_data(i,iouttime,iz)=bin_data(i,iouttime,iz)+real(mult(j))
          !          ! for ensemble DSD st deviation
          mdsd_bin(i,iouttime)= mdsd_bin(i,iouttime)+real(mult(j))/vol  ! ensemble mean DSD
          bin_data(i,iouttime,iz)=bin_data(i,iouttime,iz)+real(mult(j))/vol  ! for ensemble DSD st deviation

        end if
        if (rad(j).ge.rbin(num_bins)) then
          print*,'STOP, SD radius exceeds largest analysis bin radius.', rad(j),rbin(num_bins)
          print*,'Increase maximum bin radius and re-run.'
          stop
        endif
      end do
    end do
    ! end if

    summ0=summ0+m0
    sumsqm0=sumsqm0+m0**2

    summ6=summ6+m6
    sumsqm6=sumsqm6+m6**2

    ! calculate t10
    ! sumsqt10=sumsqt10+t10**2
    ! sumt10=sumt10+t10

    ! sumsqluck=sumsqluck+tluck**2
    ! sumluck=sumluck+tluck

    ! NOTE: dum1 = max radius
    sumsq=sumsq+dum1**2
    sum=sum+dum1

  end do  ! loop over realizations

  !......................................................................
  !......................................................................

  !443 continue

  ! check total mass concentration
  !    dum=0.
  !    do i=1,num_sd_init
  !          if (rad(i).gt.dum1) dum1=rad(i)
  !          dum=dum+mass(i)*mult(i)
  !    end do
  !    print*,'total mass concentration=',dum/vol

  var=(sumsq-(sum*sum)/real(num_r))/(real(num_r-1))
  ! vart10=(sumsqt10-(sumt10*sumt10)/real(num_r))/(real(num_r-1))
  ! varluck=(sumsqluck-(sumluck*sumluck)/real(num_r))/(real(num_r-1))

  varm0=(sumsqm0-(summ0*summ0)/real(num_r))/(real(num_r-1))
  varm6=(sumsqm6-(summ6*summ6)/real(num_r))/(real(num_r-1))

  ! output mean and variance in t10, M0, M6, and other quantities

  ! ravg = mean size of initial DSD
  ! rmax = max size of initial DSD

  ! write(6,'(3e15.5,2i6)')ravg,rmax,mu,num_sd_init,i5

  write(10,'(3e15.5,2i6,6e15.5)')ravg,rmax,mu,num_sd_init,i5, &
      sum/real(num_r),var**0.5/(sum/real(num_r)),   &  ! maximum radius
      summ0/real(num_r),varm0**0.5/(summ0/real(num_r)), &  ! total number
      summ6/real(num_r),varm6**0.5/(summ6/real(num_r))  ! reflectivitiy (6th moment)

  ! output bin means and variances
  ! get variance as a 2-step calculation
  do it=1,1
    do i=1,num_bins
      dum=mdsd_bin(i,it)/real(num_r)
      do iz=1,num_r
        mdsd_binx2(i,it)=mdsd_binx2(i,it)+(bin_data(i,it,iz)-dum)**2
      end do
      mdsd_binx2(i,it)=mdsd_binx2(i,it)/real(num_r)
    end do
  end do

  write(10,'(A, e15.5)')'Avg. no. of the total coalescence events = ', real(coa_count)/real(num_r)
  write(10,'(A, e15.5)')'Avg. no. of the total breakup events = ', real(br_count)/real(num_r)

  do it=1,1
    do i=1,num_bins-1
      ! output, note rbin_mean is shifted up one index hence the +1 in the array index
      ! total number of drops in each bin
      write(10,'(2i5,3e15.5)') it,i,rbin_mean(i+1), &
          mdsd_bin(i,it)/real(num_r),mdsd_binx2(i,it)
    end do
  end do

  close(10)

end program superdroplet_coalescence



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine sdm_outcome_droplet_breakup(icptc,icptp,sd_r1,sd_r2,sd_ncol,&
      sd_n1,sd_n2,sd_vz1,sd_vz2,&
      c_sd_f,sd_num,sd_num_c,num_sd_init,&
      sd_r,sd_n,&
      n_invd,sd_rand, &
      mass)

  implicit none

  integer, intent(in) :: icptc, icptp
  integer, intent(in) :: sd_ncol  ! how many times coalescence occurs
  real, intent(inout) :: sd_r1  ! radius of super-droplets with larger multiplicity
  real, intent(inout) :: sd_r2  ! radius of super-droplets with smaller multiplicity
  integer, intent(inout) :: sd_n1  ! multiplicity of super-droplets with large multiplicity
  integer, intent(inout) :: sd_n2  ! multiplicity of super-droplets  with small multiplicity
  integer, intent(inout) :: c_sd_f  ! the net count of new sd formation at each step
  integer, intent(in) :: sd_num  ! number of super-droplets
  integer, intent(in) :: num_sd_init  ! initial number of active super-droplets
  integer, intent(inout) :: sd_num_c  ! current active super-droplets
  real,intent(in) :: sd_vz1,sd_vz2
  integer,intent(inout) :: n_invd
  real,intent(in) :: sd_rand  !(1:sd_num) ! random numbers

  ! Input and output variables
  real, intent(inout) :: sd_r(1:sd_num)  ! equivalent radius of super-droplets
  integer, intent(inout) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
  real, intent(inout) :: mass(1:sd_num)  ! mass of super-droplets

  real :: sd_rn1, sd_rn2, sd_rn3, sd_r_ex  ! fragment sizes (radius)
  real :: eta1,eta2,muf1,muf2,sgmf1,sgmf2,Sc,Dl,Ds,Ds0,dSc,CKE,S_t, rand_m
  real :: W,Rf,Rs,Rd,Ff,fac_vol,Hsf2
  real :: sdasl_min, vol_in, vol_int, vol_o, fr_mass_ratio1, fr_mass_ratio2  !,sd_asl_tot(1:sd_numasl)
  integer  :: id_invd  ! invalid sd id
  integer :: Ff_in,sd_nf,sd_n_ex
  integer :: k,s, m_flg
  real, parameter :: sd_r_min = 50.e-6, r_aero_min = 1.e-8, ONE_PI = 3.14159
  real, parameter :: O_THRD = 1.0/3.0,TWO_THRD = 2.0/3.0, F_THRD = 4.0/3.0
  logical :: sd_rmnt  ! flag to create a new sd for remaning (non-colliding) drops
  logical :: const_sdn=.false.  ! flag to use the method conserving no. of SDs

  vol_o = sd_r1**3.0*real(sd_n1)+sd_r2**3.0*real(sd_n2)

  m_flg = 0
  sd_rmnt = .false.
  Rf = 0.0
  Rs = 0.0
  Rd = 0.0
  sd_n_ex = 0
  sd_r_ex = 0.0
  sd_rn1 = 0.0
  sd_rn2 = 0.0
  sd_rn3 = 0.0

  Dl = 2.0*max(sd_r1,sd_r2)
  Ds = 2.0*min(sd_r1,sd_r2)

  dSc = ONE_PI*7.28E-2*(Dl**2.0+Ds**2.0 - (Dl**3.0+Ds**3.0)**TWO_THRD)  !! diff. in surface energy
  CKE = ONE_PI*1.e3*Dl**3.0*Ds**3.0/(Dl**3.0+Ds**3.0)*(sd_vz1-sd_vz2)**2.0/12.0  !! Collision KE
  S_t = ONE_PI*7.28E-2*(Dl**2.0+Ds**2.0)  !! total surface energy
  W = CKE/S_t  !! Weber number
  Dl = Dl*1.e2  !!convert to cm for later use
  Ds = Ds*1.e2  !!convert to cm for later use

  !! Probability of breakup types (Rf: filament, Rs: sheet, Rd: disk)

  if (CKE >= 89.3E-6) then
    Rf = 1.11E-4*(CKE*1.e6)**(-0.654)
  else
    Rf = 1.0
  endif

  if (W >= 0.86) then
    Rs = min(0.685*(1.0-exp(-1.63*(W-0.86))), 1.0 - Rf)
  else
    Rs = 0.0
  endif

  if(Rf+Rs<1.0) then
    Rd = 1.0 - (Rf+Rs)
  else
    Rd = 0.0
  endif

  770 continue
  call rnggauss(1.0, eta1,eta2)

  if(sd_rand < Rf ) then
    !! filament breakup

    ! samllest drop stat param. (different from sd_r1 and sd_r2)
    muf1 = -3.884 + 1.115*(1.0-exp( -6.60E6*dSc))  ! mode
    sgmf1 = 0.408 - 0.105*(W-1.546)**2.0  ! std.

    !small drop remnant parameters (close to sd_r2)
    muf2 = Ds
    Hsf2 = min(54.1*W**(- 0.851)+10.4,54.1*(0.15)**(- 0.851)+10.4)
    sgmf2 = 1.0/(sqrt(2*ONE_PI)*Hsf2)

    ! randomly slecting size from lognormal and normal dist.
    sd_rn1 = max(exp(muf1 + sgmf1 * eta1)*5.e-3,sd_r_min)  !in m (1.e-2 is for cm =>m and 0.5 d => r)
    sd_rn2 = max((muf2 + sgmf2 * eta2)*5.e-3,sd_r_min)  !in m

    sd_rn1 = min(sd_rn1,(muf2-sgmf2)*5.e-3)  ! preventing satellite drops to go beyond the second mode - sigma
    sd_rn2 = min(sd_rn2,sd_r1,sd_r2)  ! preventing remnent of small drop to be larger than smallest parent

    Ff = (-2.25E04*(Dl-0.403)**2.0-37.9)*Ds**2.5 &
        + 9.67*(Dl - 0.170)**2.0+4.95  ! total fragment number (real)
    Ds0 = (Ff/2.83)**(1/1.02E04)
    if(Ds<Ds0) then
      Ff = 1.02E04*Ds**2.83+2.0
    endif
    Ff_in = max(int(Ff),3)  ! converting fragment number to integer and limiting minimum to 3

    vol_in = sd_r1**3.0*real(sd_n2*sd_ncol)+sd_r2**3.0*real(sd_n2)
    vol_int = sd_rn1**3.0*real((Ff_in-2)*(sd_n2*sd_ncol))+sd_rn2**3.0*real(sd_n2*sd_ncol)

    if(vol_in > vol_int) then
      ! remnant of the large drop from the mass conservation
      sd_rn3 = exp( O_THRD*log((vol_in -vol_int)/real(sd_n2) ))  ! in m
      sd_rn3 = max(sd_rn3, sd_r_min)
      !number of small fragments (sattelite)
      sd_nf=(Ff_in-2)*sd_ncol*sd_n2

      !adjust sd_n2 for mass conservation
      !       sd_n2=sd_n2 - nint((vol_int+sd_rn3**3*real(sd_n2) - vol_in)/sd_rn3**3)

      !adjust sd_nf for mass conservation
      sd_nf=max((Ff_in-2)*sd_ncol*sd_n2 - nint((vol_int+sd_rn3**3.0*real(sd_n2) - vol_in)/sd_rn1**3.0),0)
    else
      sd_rn3 = sd_r_min
      !number of small fragments (sattelite)
      sd_nf=max((Ff_in-2)*sd_ncol*sd_n2 - nint((vol_int+sd_r_min**3.0*real(sd_n2) - vol_in)/sd_rn1**3.0),0)
    endif

    if(const_sdn) then
      fr_mass_ratio1 = 1.25e-7*exp(3.0*muf1+0.5*9.0*sgmf1**2.0)*real((Ff_in-2)*(sd_n2*sd_ncol)) / vol_in
      fr_mass_ratio2 = fr_mass_ratio1 + 1.25e-7*(muf2**3.0+3.0*muf2*sgmf2**2.0)*(sd_n2*sd_ncol) / vol_in

      !        fr_mass_ratio1 = sd_rn1**3*real((Ff_in-2)*(sd_n2*sd_ncol)) / vol_in
      !        fr_mass_ratio2 = vol_int/ vol_in
      call random_number(rand_m)
      if(rand_m < fr_mass_ratio1) then
        sd_rn1 = sd_rn1
        elseif(rand_m >= fr_mass_ratio1 .and. rand_m < fr_mass_ratio2 ) then
        sd_rn1 = sd_rn2
      else
        sd_rn1 = sd_rn3
      endif
      if (sd_rn3 <= sd_r_min*(1.0+1.e-9)) goto 770

      if( sd_n1 > sd_n2*sd_ncol ) then
        sd_n1 = sd_n1 - sd_n2*sd_ncol
        sd_r2 = sd_rn1
        !number of fragments
        sd_n2=nint(vol_in/sd_rn1**3.0)
        sd_nf = 0  ! no extra sd formation
      else
        sd_r1 = sd_rn1
        sd_r2 = sd_rn1
        !number of fragments
        sd_n1=nint(0.5*vol_in/sd_rn1**3.0)
        sd_n2=nint(vol_in/sd_rn1**3.0) - sd_n1
        sd_nf = 0  ! no extra sd formation
      endif
      ! adjust size for  mass conservation
      vol_int = real(sd_n1)*sd_r1**3.0
      sd_r2 = exp(O_THRD*log((vol_o-vol_int)/real(sd_n2)))
    else

      if( sd_n1 > sd_n2*sd_ncol ) then
        sd_rmnt = .true.
        sd_n1 = sd_n1 - sd_n2*sd_ncol
        if(sd_r1>sd_r2) then
          sd_n_ex = sd_n2
          sd_r_ex = sd_rn3
          sd_r2 = sd_rn2
          sd_n2 = sd_n2*sd_ncol
        else
          sd_n_ex = sd_n2*sd_ncol
          sd_r_ex = sd_rn2
          sd_r2 = sd_rn3
        endif
      else
        if(sd_r1>sd_r2) then
          sd_r2 = sd_rn2
          sd_r1 = sd_rn3
          sd_n1 = sd_n2
          sd_n2 = sd_n2*sd_ncol
        else
          sd_r2 = sd_rn3
          sd_r1 = sd_rn2
        endif
      endif

    endif

  else  !sheet or disk
    if(sd_rand < Rf+Rs ) then
      !! sheet breakup
      muf1 =  -3.65 + 0.51*W
      sgmf1 = 0.279 + 1.91E4*CKE
      sd_rn1 = max(exp(muf1 + sgmf1 * eta1)*5.e-3,sd_r_min)  !m
      sd_rn1 = min(sd_rn1,sd_r1,sd_r2)
      Ff_in = max(floor(5.0 * erf((S_t - 2.53E-6)/(1.85E-6)) + 6.0),2)
    else
      !! disk breakup (similar to the sheet but with different parameterizations)
      muf1 = -2.905 + 1.224*Ds/Dl
      sgmf1 = 0.0949 + 2.131*Dl - 2.986 * Ds
      sd_rn1 = max(exp(muf1 + (sgmf1) * eta1)*5.e-3,sd_r_min)  !m
      sd_rn1 = min(sd_rn1,sd_r1,sd_r2)
      Ff_in = max(floor(297.5 + 23.7*log(CKE)),2)
    endif

    vol_in = sd_r1**3.0*real(sd_n2*sd_ncol)+sd_r2**3.0*real(sd_n2)
    vol_int = sd_rn1**3.0*real((Ff_in-1)*(sd_n2*sd_ncol))

    if(vol_in > vol_int) then
      ! remnant of large drop from mass conservation
      sd_rn3 = exp( O_THRD*log(max((vol_in -vol_int)/real(sd_n2),sd_r_min**3.0) ))  ! in m
      !number of small fragments (sattelite)
      sd_nf=(Ff_in-1)*sd_ncol*sd_n2
      !adjust sd_n2 for mass conservation
      !        sd_n2=sd_n2 - nint((vol_int+sd_rn3**3*real(sd_n2) - vol_in)/sd_rn3**3)

      !adjust number of small fragments (sattelite)
      sd_nf=max((Ff_in-1)*sd_ncol*sd_n2 - nint((vol_int+sd_rn3**3.0*real(sd_n2) - vol_in)/sd_rn1**3.0),0)
    else
      sd_rn3 = sd_r_min
      !number of small fragments (sattelite)
      sd_nf=max((Ff_in-1)*sd_ncol*sd_n2 - nint((vol_int+sd_r_min**3.0*real(sd_n2) - vol_in)/sd_rn1**3.0),0)
    endif

    if(const_sdn) then
      fr_mass_ratio1 = 1.25e-7*exp(3.0*muf1+0.5*9.0*sgmf1**2.0)*real((Ff_in-1)*(sd_n2*sd_ncol)) / vol_in
      !        fr_mass_ratio1 = vol_int/ vol_in
      call random_number(rand_m)
      if(rand_m < fr_mass_ratio1) then
        sd_rn1 = sd_rn1
      else
        sd_rn1 = sd_rn3
      endif
      if (sd_rn3 <= sd_r_min*(1.0+1.e-9)) goto 770

      if( sd_n1 > sd_n2*sd_ncol ) then
        sd_n1 = sd_n1 - sd_n2*sd_ncol
        sd_r2 = sd_rn1
        !number of fragments
        sd_n2=nint(vol_in/sd_rn1**3.0)
        sd_nf = 0  ! no extra sd formation
      else
        sd_r1 = sd_rn1
        sd_r2 = sd_rn1
        !number of fragments
        sd_n1=nint(0.5*vol_in/sd_rn1**3.0)
        sd_n2=nint(vol_in/sd_rn1**3.0) - sd_n1
        sd_nf = 0  ! no extra sd formation
      endif
      ! adjust size for  mass conservation
      vol_int = real(sd_n1)*sd_r1**3.0
      sd_r2 = exp(O_THRD*log((vol_o-vol_int)/real(sd_n2)))

    else
      if( sd_n1 > sd_n2*sd_ncol ) then
        sd_r2 = sd_rn3
        sd_n1 = sd_n1 - sd_n2*sd_ncol
      else
        if(sd_r1>sd_r2) then
          sd_r2 = sd_rn1
          sd_r1 = sd_rn3
          sd_n1 = sd_n2
          sd_n2 = sd_nf
          sd_nf = 0
          !           sd_n2 = int(real(sd_nf)*0.5) !for spliting
          !           sd_nf = sd_nf-sd_n2  !for spliting
        else
          sd_r2 = sd_rn3
          sd_r1 = sd_rn1
          sd_n1 = sd_nf
          sd_nf = 0
          !           sd_n1 = int(real(sd_nf)*0.5)  !for spliting
          !           sd_nf = sd_nf - sd_n1  !for spliting
        endif
      endif

    endif

  endif  !! breakup mode

  !! Additional mass conservation steps
       vol_int = real(sd_n1)*sd_r1**3.0 + real(sd_n2)*sd_r2**3.0 + real(sd_n_ex)*sd_r_ex**3.0
       if(vol_o > vol_int .and. sd_nf >0) then
        sd_rn1 = exp(O_THRD*log((vol_o-vol_int)/real(sd_nf)))
       elseif(vol_o > vol_int .and. sd_nf <= 0) then
         sd_nf = nint((vol_o-vol_int)/sd_rn1**3.0)
       elseif(vol_int > vol_o) then
        sd_rn1 = 0.0
        sd_nf = 0
        sd_r2 = exp(O_THRD*log((real(sd_n2)*sd_r2**3.0 - (vol_int-vol_o) )/real(sd_n2)))
       endif

  !!---------------------------------------------------------
  !! re-map the outcomes to parent superdroplets

  if( sd_n(icptc) > sd_n(icptp) ) then
    sd_n( icptc )  = sd_n1
    sd_r( icptc )  = sd_r1
    sd_n( icptp )  = sd_n2
    sd_r( icptp )  = sd_r2
    mass(icptc)=F_THRD*ONE_PI*997.*sd_r1**3.0
    mass(icptp)=F_THRD*ONE_PI*997.*sd_r2**3.0
  else
    sd_n( icptp )  = sd_n1
    sd_r( icptp )  = sd_r1
    sd_n( icptc )  = sd_n2
    sd_r( icptc )  = sd_r2

    mass(icptc)=F_THRD*ONE_PI*997.*sd_r2**3.0
    mass(icptp)=F_THRD*ONE_PI*997.*sd_r1**3.0

  end if

  !!--------------------------------------------------------
  !! update new superdroplet properties (creating a new super-particle)
  if(sd_rmnt) then

    if(n_invd <= sd_num-num_sd_init) call merge_sd2(sd_r(1:sd_num_c),sd_n(1:sd_num_c), &
        mass(1:sd_num_c),sd_num_c,sd_r_ex,sd_n_ex,m_flg)

    if(m_flg .eq. 0) then
      c_sd_f = c_sd_f + 1
      id_invd = sd_num_c+1
      if( n_invd<2) then
        write(*,*) 'buffer test-------',  c_sd_f, n_invd
        write(*,'(2a)')"  ### [SDM] : warning for buffer size limit",  &
            " @ stop to form super-droplets as aerosol ###"
        stop
      endif
      sd_num_c = sd_num_c+1
      n_invd = n_invd -1

      sd_r(id_invd) = sd_r_ex
      sd_n(id_invd) = sd_n_ex
      mass(id_invd)=F_THRD*ONE_PI*997.*sd_r_ex**3.0
    endif
  endif


  if(sd_nf  > 0 .and. sd_rn1 > 0.0) then

    m_flg = 0
    if(n_invd <= sd_num-num_sd_init) call merge_sd2(sd_r(1:sd_num_c),sd_n(1:sd_num_c), &
        mass(1:sd_num_c),sd_num_c,sd_rn1,sd_nf,m_flg)

    if(m_flg .eq. 0) then
      c_sd_f = c_sd_f + 1
      id_invd = sd_num_c+1
      if( n_invd<2 ) then
        write(*,*) 'buffer test-------',  c_sd_f, n_invd
        write(*,'(2a)')"  ### [SDM] : warning for buffer size limit",  &
            " @ stop to form super-droplets as aerosol ###"
        stop
      endif

      sd_num_c = sd_num_c+1
      n_invd = n_invd -1
      sd_n(id_invd) = sd_nf

      sd_r(id_invd) = sd_rn1
      mass(id_invd)=F_THRD*ONE_PI*997.*sd_rn1**3.0
    endif
  endif


  return
end subroutine sdm_outcome_droplet_breakup

!!----------------------------------
subroutine rnggauss(sigma, y1,y2)

  implicit none
  !! Box-Muller transform algorithm to generate Gaussian random numbers
  real :: x1, x2, w, y1, y2, sigma, rand

  !    call random_init(.false., .false.)
  w = 10.0
  do while ( (w .ge. 1.0).or.(w .eq. 0.0) )
    call random_number(rand)
    x1 = 2.0 * rand - 1.0
    call random_number(rand)
    x2 = 2.0 * rand - 1.0
    w = x1 * x1 + x2 * x2
  end do

  w = sigma*sqrt( (-2.0 * log( w ) ) / w )
  y1 = (x1) * w
  y2 = (x2) * w

  return
end subroutine rnggauss

!!----------------------------------
subroutine merge_sd(sd_r,sd_n,mass,sd_num,sd_num_c,n_invd)

  implicit none
  integer, intent(inout) :: sd_num
  integer, intent(inout) :: sd_num_c,n_invd
  real, intent(inout) :: sd_r(1:sd_num)  ! equivalent radius of super-droplets
  integer, intent(inout) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
  real, intent(inout) :: mass(1:sd_num)  ! mass of super-droplets

  real, parameter :: O_THRD = 1.0/3.0, F_THRD = 4.0/3.0, ONE_PI = 3.14159
  real, parameter :: tol_merge = 1.e-6  ! tolerance for merging (um)

  real :: sd_r_m
  integer :: sd_n_m, ind_m, ind_m2, m, n

  do m=1,2
    ind_m =minloc(sd_r,1,sd_r.gt.0.0)
    sd_r_m = sd_r(ind_m)
    sd_n_m = sd_n(ind_m)
    sd_r(ind_m:sd_num-1) = sd_r(ind_m+1:sd_num)
    sd_n(ind_m:sd_num-1) = sd_n(ind_m+1:sd_num)
    ind_m2 = minloc(sd_r,1,sd_r.gt.0.0)
    if(abs(sd_r_m - sd_r(ind_m2)) > tol_merge) then
      sd_r(sd_num_c) = sd_r_m
      sd_n(sd_num_c) = sd_n_m
      go to 200
    endif
    sd_r(ind_m2) = exp(O_THRD*log((sd_r(ind_m2)**3.0 * sd_n(ind_m2) + sd_r_m**3.0 * sd_n_m)/(sd_n(ind_m2) + sd_n_m)) )
    sd_n(ind_m2) = sd_n_m + sd_n(ind_m2)
    mass(ind_m2)=F_THRD*ONE_PI*997.*sd_r(ind_m2)**3.0

    sd_r(ind_m) = 0.
    sd_n(ind_m) = 0
    mass(ind_m) = 0.
    sd_num_c =sd_num_c - 1
    n_invd = n_invd + 1
  end do

  200 continue
  return
end subroutine merge_sd

subroutine merge_sd2(sd_r,sd_n,mass,sd_num,sd_r_ex,sd_n_ex,m_flg)

  implicit none
  real, intent(in) :: sd_r_ex
  integer, intent(in) :: sd_n_ex, sd_num
  real, intent(inout) :: sd_r(1:sd_num)  ! equivalent radius of super-droplets
  integer, intent(inout) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
  real, intent(inout) :: mass(1:sd_num)  ! mass of super-droplets
  integer, intent(out) :: m_flg

  real :: sd_dr(1:sd_num)
  real, parameter :: O_THRD = 1.0/3.0, F_THRD = 4.0/3.0, ONE_PI = 3.14159
  integer :: ind_sm
  logical :: merge_all = .false.  ! flag for merging all new SDs
  real, parameter :: tol_merge = 0.1  ! tolerance for merging

  sd_dr = abs(sd_r-sd_r_ex)
  ind_sm = minloc(sd_dr,1,sd_dr.lt.sd_r_ex*0.5)
  if(ind_sm .eq. 0) then
    m_flg=0
    return
  endif
  if(merge_all .or. (abs(sd_r(ind_sm) - sd_r_ex) < tol_merge*min(sd_r(ind_sm),sd_r_ex))) then
    sd_r(ind_sm) = exp(O_THRD*log((sd_r(ind_sm)**3.0 * sd_n(ind_sm) + sd_r_ex**3.0 * sd_n_ex) &
        /(sd_n(ind_sm) + sd_n_ex)) )
    sd_n(ind_sm) = sd_n_ex + sd_n(ind_sm)
    mass(ind_sm)=F_THRD*ONE_PI*997.*sd_r(ind_sm)**3.0
    m_flg=1
  else
    m_flg=0
  endif
  return
end subroutine merge_sd2

!----------------------
!! Terminal fallspeed (m/s) of a water drop from its radius (m).
!! Piecewise power-law fit (Beard 1976), shared by all three collection kernels.
function fallspeed(radius) result(vt)
  implicit none
  real, intent(in) :: radius
  real :: vt, dia, amg
  real, parameter :: pi = 3.14159

  dia = 2.*radius
  amg = pi/6.*997.*dia**3*1000.  ! factor of 1000 is to convert kg to g
  if (dia*1.e+6.le.134.43) then
    vt = 4.5795e+3*amg**(2./3.)
    elseif (dia*1.e+6.lt.1511.64) then
    vt = 4.962e+1*amg**(1./3.)
    elseif (dia*1.e+6.lt.3477.84) then
    vt = 1.732e+1*amg**(1./6.)
  else
    vt = 9.17
  endif
end function fallspeed
!---------------------
