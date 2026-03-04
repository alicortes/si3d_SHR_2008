!************************************************************************
  MODULE si3d_Mixing
!************************************************************************
!
!  Purpose: Define vertical mixing coefficients for momentum and mass
!           Includes the schemes originally coded by Peter Smith and
!           the 2 Eqs. model proposed by Mellor&Yamada (level 2.5) and later
!           modified by Kantha & Clayson.
!
!  Revisions:
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!  05/27/05	         F.J. Rueda	       Original F90 version
!
!-------------------------------------------------------------------------

  USE si3d_Types

  IMPLICIT NONE
  SAVE

  CONTAINS


!***********************************************************************
SUBROUTINE turb
!***********************************************************************
!
!  Purpose: To compute the vertical distribution of the vertical
!           eddy coefficients at all horizontal nodal points. The
!           choice of a turbulence model depends on the parameter
!           `iturb'.
!
!             if iturb = 0 --> eddy coefficients are constants
!             if iturb = 1 --> eddy viscosities & diffusivities calculated
!                              from TKE & a length scale given by 
!                              a 2Eqs. model (Mellor Yamada 2.5)                               
!
!           Note: The vertical eddy coefficients are defined at the
!                 interfaces located vertically between pressure-pts. 
!                 Later in subroutine  matmom  they are interpolated to
!                 the interfaces located vertically between the u-pts 
!                 and the v-pts where they are used in the computations.
!                 The index  k  for a particular layer references the
!                 eddy coefficients at the upper interface of the layer.
!
!  Revisions:
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!
!-----------------------------------------------------------------------

   !.....Local variables.....
   INTEGER :: i, j, k, l, kms, k1s, nwlayers
   REAL (real_G1), DIMENSION(1 :km1) :: drhodz, rhoavg, N2, xl, deltaz
   REAL (real_G1) :: Sm, Sh, Gh, Rt

   !.....Timing.....
   REAL, EXTERNAL :: TIMER
   REAL :: btime, etime
   btime = TIMER(0.0)
   n_turb = n_turb + 1

   SELECT CASE (iturb)

   !          ----- Method 0: Constant eddy coefficients -------
   CASE (0)

     !.....Loop horizontally over pressure-points.....
     DO l = 1, lm

       ! .... Map 3D-(i,j) from 2L-l index
       i = l2i(l); j = l2j(l);

       ! ... Define top & bottom layers
       kms = kmz(i,j); k1s = k1z(i,j)

       ! Set eddy coefficients at the free surface to zero
       Av(k1s,l) = 0.0; Dv(k1s,l) = 0.0   ! unnecessary
       IF ( kms > k1s ) THEN   ! Two or more layers
         DO k = k1s+1, kms
           Av(k,l) = Av0;
           Dv(k,l) = Dv0; 
         END DO
       END IF
       ! Set eddy coefficients at the bottom boundary to zero
       Av(kms+1,l) = 0.0; Dv(kms+1,l) = 0.0   
     END DO

   !          ----- Method 1,2: Mellor-Yamada 2-equation level  -----
   CASE(1,2) 

     !.....Sweep over wet pressure points
     DO l = 1, lm

       ! .... Map 3D-(i,j) from 2L-l index
       i = l2i(l); j = l2j(l);

       !.....Compute the number of wet layers.....
       kms = kmz(i,j); k1s = k1z(i,j) 
       nwlayers = (kms-k1s) + 1

       ! ... Ignore 1-layer colums
       IF (nwlayers <= 1) CYCLE

       DO k = k1s+1, kms

         ! ... Calculate density gradients @ interfaces
         deltaz(k) = 0.5 * (hp  (k-1,l) + hp  (k,l))
         rhoavg(k) = 0.5 * (rhop(k-1,l) + rhop(k,l)) + 1000.
         drhodz(k) = (rhop(k-1,l) - rhop(k,l))/deltaz(k)
         N2(k)     = - g * drhodz(k) / rhoavg(k) 

         ! ... Calculate length scale at time n 
         xl(k)    = q2lp (k,l) / q2p (k,l) 
  
         ! ... Length scale limitation from Galperin et al (1988)
         IF(N2(k)>0.0) xl(k)=MIN(xl(k),0.53*DSQRT(q2p(k,l)/N2(k)))
         
         ! ... Evaluate transfer coefficients at time n
         Gh = - N2(k) * xl(k)**2 / q2p(k,l)
         Gh = MAX( Gh_min_Kc,MIN(Gh_max_Kc, Gh) )  
         Sh = t_1/(1.- Gh * t_2)
         Sm = (t_3 + Sh * Gh * t_4 )/(1.-t_5*Gh)
         Rt = DSQRT (q2p(k,l)) * xl(k)
         Av(k,l) =  Rt * Sm +  AvMolecular
         Dv(k,l) =  Rt * Sh +  DvMolecular
          
       END DO

       ! ... For wetting or drying cells that become small in thickness
       IF (hp(k1s,l)<1.E-2) THEN
         Av(k1s+1,l) = MAX(Av(k1s+1,l),1.E-4); 
         Dv(k1s+1,l) = MAX(Dv(k1s+1,l),1.E-4);
       ENDIF

       ! ... Assign transfer coefficients at top & bottom surfaces 
       Av(1:k1s,l) = 0.0; Av(kms+1:km1,l) = 0.0
       Dv(1:k1s,l) = 0.0; Dv(kms+1:km1,l) = 0.0

     END DO


   !          ----- Method 3 and on: GLS model of Burchard et al.  -----
   CASE(3:) 

     !.....Sweep over wet pressure points
     DO l = 1, lm

       ! .... Map 3D-(i,j) from 2L-l index
       i = l2i(l); j = l2j(l);

       !.....Compute the number of wet layers.....
       kms = kmz(i,j); k1s = k1z(i,j) 
       nwlayers = (kms-k1s) + 1

       ! ... Ignore 1-layer colums
       IF (nwlayers <= 1) CYCLE

       DO k = k1s+1, kms

         ! ... Calculate density gradients @ interfaces
         deltaz(k) = 0.5 * (hp  (k-1,l) + hp  (k,l))
         rhoavg(k) = 0.5 * (rhop(k-1,l) + rhop(k,l)) + 1000.
         drhodz(k) = (rhop(k-1,l) - rhop(k,l))/deltaz(k)
         N2(k)     = - g * drhodz(k) / rhoavg(k) 

         ! ... Calculate length scale at time n 
         xl(k) = (q2p (k,l)**(-xm/xn))*(q2lp(k,l)**(1./xn))*(xcnu**(-xp/xn))  

         ! ... Length scale limitation from Galperin et al (1988)
         IF(N2(k)>0.0) xl(k)=MIN(xl(k),DSQRT( 0.56 * q2p(k,l)/N2(k)))
         
         ! ... Evaluate transfer coefficients at time n
         Gh = - N2(k) * xl(k)**2. / (2.* q2p(k,l))
         Gh = MAX( Gh_min_Kc,MIN(Gh_max_Kc, Gh) )  
         Sh = t_1/(1.- Gh * t_2)
         Sm = (t_3 + Sh * Gh * t_4 )/(1.-t_5*Gh)
         Rt = DSQRT (2.E0*q2p(k,l)) * xl(k)
         Av(k,l) =  Rt * Sm +  AvMolecular
         Dv(k,l) =  Rt * Sh +  DvMolecular
             
       END DO

       ! ... For wetting or drying cells that become small in thickness
       IF (hp(k1s,l)<1.E-2) THEN
         Av(k1s+1,l) = MAX(Av(k1s+1,l),1.E-4); 
         Dv(k1s+1,l) = MAX(Dv(k1s+1,l),1.E-4);
       ENDIF

       ! ... Assign transfer coefficients at top & bottom surfaces 
       Av(1:k1s,l) = 0.0; Av(kms+1:km1,l) = 0.0
       Dv(1:k1s,l) = 0.0; Dv(kms+1:km1,l) = 0.0

     END DO

   END SELECT

   !.....Compute CPU time spent in subroutine.....
   etime = TIMER(0.0)
   t_turb = t_turb + (etime - btime)

END SUBROUTINE turb


!***********************************************************************
SUBROUTINE Solve2EquationModel
!***********************************************************************
!
!  Purpose: Solve a 2 equation model for turbulence quantities (TKE &
!           a generic length scale variable).
!
!  Revisions:
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!  11/15/05          F.J. Rueda        Original version
!
!-----------------------------------------------------------------------

 SELECT CASE ( iturb )   

  CASE (1,2) ! Uses the MY2.5 formulation with Dirichlet BC

    CALL SolveQ2l

  CASE (3:)  ! Uses GLS formulation (inc. k-kl) with Neuman BC

    CALL solve_TKEandPSI_NBC

 END SELECT

END SUBROUTINE Solve2EquationModel

!***********************************************************************
SUBROUTINE SolveQ2l
!***********************************************************************
!
!  Purpose: Solve a 2 equation model for turbulence quantities (2*TKE &
!           a generic length scale variable - in this case 2*TKE*l).
!
!  Revisions:
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!
!-----------------------------------------------------------------------

   !.....Local variables.....
   REAL (real_G1), DIMENSION(1:km1) ::  zfromb, zfromt, deltaz, deltazp
   REAL (real_G1), DIMENSION(1:km1) ::  drhodz, rhoavg, xl, dvdz, dudz, &
   &                                     ShearP, BuoyP, dcoeff, N2, N2p, rho_c
   REAL (real_G1) :: Sm, Sh, Gh, dum_1, taurb, taurs, zfromb0, zfromt0, Dissipijk
   INTEGER        :: i, j, k, l, istat, nwlayers, kms, k1s, nn, in, jn
   REAL           :: twodt1, htot, vsurf, usurf, ustar, rhoxh

   ! .. Initialize twodt1
   twodt1 = twodt/istep

   ! ... Initialize variables for basin scale energy balances
   IF ( iobal > 0 .AND. istep > 1) THEN
     ShearProduction    = 0.E0 
     BuoyancyProduction = 0.E0
     Dissipation        = 0.E0
     TKinE              = 0.E0
   ENDIF

   !.....Sweep over wet pressure points
   DO l = 1, lm

       ! ... 3D-(i,j) indexes for l
       i = l2i(l); j = l2j(l);

       !.....Compute the number of wet layers.....
       kms = kmz(i,j); k1s = k1z(i,j); 
       nwlayers = (kms-k1s) + 1

       !.....Ignore 1-layer columns
       IF (nwlayers <= 1) CYCLE

       !.....Calculate total depth
       htot = SUM(hp(k1s:kms,l));

       ! Compute the array of vertical distances from the bottom
       ! of the water column to the top of each layer
       zfromb0 = 0.0
       DO k = kms, k1s+1, -1
          zfromb0 = zfromb0 + hp(k,l)
          zfromb(k) = zfromb0
       END DO
       zfromb(k1s  ) = htot
       zfromb(kms+1) = 0.0E0

       ! Compute the array of vertical distances from the top
       ! of the water column to the top of each layer
       zfromt0 = 0.0
       DO k = k1s+1, kms
          zfromt0   = zfromt0 + hp(k-1,l)
          zfromt(k) = zfromt0
       END DO
       zfromt(k1s  ) = 0.0E0
       zfromt(kms+1) = htot

       ! ... Calculate length scale at time n
       xl(k1s+1:kms) = q2lp(k1s+1:kms,l)/ q2p(k1s+1:kms,l) 
       xl(k1s)   = 0.0
       xl(kms+1) = 0.0


       ! ----- TURBULENT KINETIC ENERGY ( q2 ) equations -----------------

       ! ... Calculate shear & buoyancy source terms
       DO k = k1s+1, kms

         ! ... Calculate density  gradients @ time n
         deltaz(k) = 0.5 * (hp  (k-1,l) + hp  (k,l))
         rhoavg(k) = 0.5 * (rhop(k-1,l) + rhop(k,l)) + 1000. 
         drhodz(k) =       (rhop(k-1,l) - rhop(k,l))/deltaz(k)
         N2(k)     = - g / rhoavg(k) * drhodz (k)

         ! ... Evaluate shear           
         dudz(k)  = 0.5*( up(k-1,l)+up(k-1,lWC(l)) -   &
         &                up(k  ,l)-up(k  ,lWC(l)) ) / deltaz(k)
         dvdz(k)  = 0.5*( vp(k-1,l)+vp(k-1,lSC(l)) -   &
         &                vp(k  ,l)-vp(k  ,lSC(l)) ) / deltaz(k)

         ! ... Length scale limitation from Galperin et al (1988) 
         IF (N2(k)>0.0E0) xl(k)=MIN(xl(k),0.53*DSQRT(q2p(k,l)/N2(k)))
 
         ! ... Calculate production of TKE @ interfaces 
         ShearP(k)=  Av(k,l)*( dudz(k) **2. + dvdz(k)**2. )
         BuoyP (k)= -Dv(k,l)*( N2 (k)                     ) 

       END DO

       ! ... Form diffusion coefficients for q2 & q2l & time n
       dcoeff (k1s:kms) = Sq * 0.50* (xl(k1s:kms  )+ xl(k1s+1:kms+1  )) *  &                             
       &               DSQRT ( 0.50*(q2p(k1s:kms,l)+q2p(k1s+1:kms+1,l)) )  
    
       ! ... Form tridiagonal matrix [aa] ...............................

       ! a. Define upper diagonal terms
       aaT(3,k1s     ) = 0.0
       aaT(3,k1s+1:kms) = - dcoeff(k1s+1:kms) /                            &
       &  (hp(k1s+1:kms,l) * 0.50 * (hp(k1s+1:kms,l)+hp(k1s:kms-1,l)))
       aaT(3,kms+1   ) = 0.0

       ! b. Define lower diagonal terms
       aaT(1,kms+1   ) = 0.0
       aaT(1,k1s+1:kms) = - dcoeff(k1s :kms-1) /                           &
       &  (hp(k1s:kms-1,l)  * 0.50 * (hp(k1s+1:kms,l)+hp(k1s:kms-1,l)))
       aaT(1,k1s     ) = 0.0

       ! c. Define center diagonal terms
       aaT(2,k1s     )  = 3./twodt1
       aaT(2,k1s+1:kms) = 3./twodt1 - aaT(1,k1s+1:kms) - aaT(3,k1s+1:kms)  &   
       &          + 2. * ( DSQRT(q2p(k1s+1:kms,l))/ (B_1*xl(k1s+1:kms)) )
       aaT(2,kms+1   )  = 3./twodt1

       !.....Form r.h.s. matrix [ds_t]................................
       dsT(k1s+1:kms)  = 4. * q2p (k1s+1:kms,l)/twodt1                     &
                       -      q2pp(k1s+1:kms,l)/twodt1  
       DO k = k1s+1, kms
         IF ( BuoyP(k) >= 0.0 ) THEN
            dsT(k) = dsT(k) + 2. * (ShearP(k) + BuoyP(k))
         ELSE 
            dsT(k) = dsT(k) + 2. * (ShearP(k)           )
            aaT(2,k) = aaT(2,k)               - BuoyP(k) * 2. / q2p(k,l)
         ENDIF 
       ENDDO

       ! ... Bottom boundary condition ...............................
       ustar = cd  * ( (0.5*(u(kms,l) + u(kms,lWC(l))))**2                 &          
       &            +  (0.5*(v(kms,l) + v(kms,lSC(l))))**2 )
       dsT(kms+1) = 3.*B_1**(2./3.)*ustar/twodt1
 
       ! ... Surface boundary condition ..............................
       usurf = 0.5*(up(k1u(i,j),l) + up(k1u(i-1,j),lWC(l)) )           
       vsurf = 0.5*(vp(k1v(i,j),l) + vp(k1v(i,j-1),lSC(l)) ) 
       ustar = cdw(i,j)*rhoair * ((uair(i,j)-usurf)**2.+     &
                                  (vair(i,j)-vsurf)**2.)/1000.
       dsT(k1s  ) = 3.*B_1**(2./3.)*ustar/twodt1
       
       !.....Solve tridiagonal system for vertical distribution of TKE
       CALL tridT (aaT, dsT, sal1T, k1s, kms+1, kms+2, nwlayers+1)

       !.....Define TKE at next time step....
       q2(k1s:kms+1,l) = MAX(q2_min,sal1T(1:nwlayers+1))
       q2(k1 :k1s-1,l) = q2(k1s,l)

       ! ... Define variables for basin scale energy balances
       IF (iobal > 0 .AND. istep > 1) THEN
         DO k = k1s+1, kms
           rhoxh = (rhop(k,l)+1000.)*hp(k,l)
           Dissipijk  = q2(k,l) * DSQRT(q2p(k,l))/ (B_1*xl(k))
           ShearProduction    = ShearProduction    + ShearP(k)*rhoxh
           BuoyancyProduction = BuoyancyProduction + BuoyP (k)*rhoxh
           Dissipation        = Dissipation        + Dissipijk*rhoxh
           TKinE              = TKinE              + q2(k,l)  *rhoxh
         ENDDO
       ENDIF 

       ! ----- EQUATIONS for TURBULENT LENGTH SCALE ( q2l ) ----------


       ! ... Form tridiagonal matrix [aa] ............................

       ! a. Define upper diagonal terms (same as for q2)

       ! b. Define lower diagonal terms (same as for q2)

       ! c. Define center diagonal terms - Wall function as proposed by M&Y
       DO k = k1s+1, kms
         aaT(2,k) = 3./twodt1 - aaT(1,k) - aaT(3,k)                      & 
                  + DSQRT(q2p(k,l))/ (B_1*xl(k))  *                      &
         &   ( 1. + E_2 * ( xl(k)/(kappa*zfromb(k)))** 2. +              &
         &          E_3 * ( xl(k)/(kappa*zfromt(k)))** 2. ) 
       ENDDO
       aaT(2,k1s  ) = 3./twodt1
       aaT(2,kms+1) = 3./twodt1

       !.....Form r.h.s. matrix [ds_t].....................................
       SELECT CASE (iturb)
       CASE (1) ! Original MY2.5 formulation  
         DO k = k1s+1, kms
          IF ( BuoyP(k) >= 0 ) THEN
            dsT(k  ) = xl(k   )*(E_1*ShearP(k)+E_1*BuoyP(k))
          ELSE 
            dsT(k  ) = xl(k   )*(E_1*ShearP(k)             )
            aaT(2,k) = aaT(2,k)              - E_1*BuoyP(k)/q2p(k,l)
          ENDIF
         ENDDO
       CASE (2:) !k-kl implementation of Burchard et. al 1999
         DO k = k1s+1, kms
          IF ( BuoyP(k) >= 0 ) THEN
            dsT(k  ) = xl(k   )*(E_1*ShearP(k)+2.00*BuoyP(k)) 
          ELSE 
            dsT(k  ) = xl(k   )*(E_1*ShearP(k)              ) 
            aaT(2,k) = aaT(2,k)              - 5.06*BuoyP(k)/q2p(k,l)
          ENDIF
        ENDDO
       END SELECT

       dsT(k1s+1:kms) = dsT(k1s+1:kms)                       &
        &             + 4 * q2lp (k1s+1:kms,l)/twodt1        &
        &             -     q2lpp(k1s+1:kms,l)/twodt1  

       ! ... Enforce Dirichlet bottom boundary condition ................
       dsT(kms+1) = 0.0
 
       ! ... Enforce Dirichlet surface boundary condition ...............
       dsT(k1s  ) = 0.0
         
       !.....Solve tridiagonal system for vertical distribution of TKE .
       CALL tridT (aaT, dsT, sal1T, k1s, kms+1, kms+2, nwlayers+1)

       !.....Define TKE at next time step.... 
       !     Make sure that Lc > alpha * Lk -Ivey&Imberger, 1991) 
       q2l(k1s:kms+1,l) = MAX(q2l_min,sal1T(1:nwlayers+1))
       q2l(k1 :k1s-1,l) = q2l(k1s,l)

   END DO

   IF (iobal > 0 .AND. istep == 1) THEN
     ShearProduction    = ShearProduction    * dx * dy * dt
     BuoyancyProduction = BuoyancyProduction * dx * dy * dt
     Dissipation        = Dissipation        * dx * dy * dt 
     TKinE              = 0.5 * TKinE        * dx * dy * dt 
     ShearCum = ShearCum + ShearProduction
     BuocyCum = BuocyCum + BuoyancyProduction
     DisspCum = DisspCum + Dissipation
   ENDIF

END SUBROUTINE SolveQ2l

!************************************************************************
SUBROUTINE solve_TKEandPSI_NBC
!************************************************************************
!
!  Purpose: Solves the transport equation for TKE and PSI. 
!           It uses a 2-level fully implicit scheme to solve the 
!           vertical diffusion equation. Dissipation is discretized at n+1
!           & shear/buoyancy production at time n. Uses Neuman BC,
!           specifying fluxes at the boundaries. 
!
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!  11/15/05          F.J. Rueda        Original f90 code
!
!------------------------------------------------------------------------

   !.....Local variables.....
   REAL (real_G1), DIMENSION(1:km1) :: zfromb, zfromt, deltaz, xfwall,xc3
   REAL (real_G1), DIMENSION(1:km1) :: drhodz, rhoavg, xl, dvdz, dudz
   REAL (real_G1), DIMENSION(1:km1) :: shearP, buoycP, dcoeff, N2, N2i, N2j
   REAL (real_G1) :: ustarb, ustars, zfromb0, zfromt0, dcoeffS, dcoeffB
   INTEGER :: i, j, k, l, istat, nwlayers, k1s, kms
   INTEGER :: nn, in, jn
   REAL (real_G1)  :: ec1, ec2, ec3
   REAL (real_G1)  :: rc1, rc2, rc3
   REAL (real_G1)  :: fpb, fps, q2s, q2b
   REAL (real_G1)  :: limit_val
   REAL            :: z0s, z0b, zs, zb, twodt1, htot, usurf, vsurf
   REAL, PARAMETER :: kappa = 0.40 ! Von Karman constant
    
   ! ... Form coefficients & powers 
   ec1 = xcnu ** ( 3. + xp/xn )
   ec2 = 3./2. + (xm/xn) - 1.
   ec3 = -1./xn
   rc1 = ec1
   rc2 = 3./2. + (xm/xn) 
   rc3 = -1./xn 
   z0s = 1.E-3; ! Fixed values
   z0b = 1.E-3;

   ! .. Initialize twodt1
   twodt1 = twodt/istep

   !.....Sweep over wet pressure points
   DO l = 1, lm

       ! ... 3D-(i,j) indexes for l
       i = l2i(l); j = l2j(l);

       !.....Compute the number of wet layers.....
       kms = kmz(i,j); k1s = k1z(i,j); 
       nwlayers = (kms-k1s) + 1

       !.....Ignore 1-layer columns
       IF (nwlayers <= 1) CYCLE


       ! ... ONLY USE FOR MY2.5 *********************************************
       !.....Calculate total depth
       htot = SUM(hp(k1s:kms,l));

       ! Compute the array of vertical distances from the bottom
       ! of the water column to the top of each layer
       zfromb0 = 0.0
       DO k = kms, k1s+1, -1
          zfromb0 = zfromb0 + hp(k,l)
          zfromb(k) = zfromb0
       END DO
       zfromb(k1s  ) = htot
       zfromb(kms+1) = z0b

       ! Compute the array of vertical distances from the top
       ! of the water column to the top of each layer
       zfromt0 = 0.0
       DO k = k1s+1, kms
          zfromt0   = zfromt0 + hp(k-1,l)
          zfromt(k) = zfromt0
       END DO
       zfromt(k1s  ) = z0s
       zfromt(kms+1) = htot

       ! ... Calculate length scale at time n
       xl(k1s+1:kms) = q2p (k1s+1:kms,l)**(-xm/xn)*     &
       &               q2lp(k1s+1:kms,l)**( 1./xn)*     &
       &               xcnu**(-xp/xn)       	    
       xl(k1s)   = kappa * z0s
       xl(kms+1) = kappa * z0b

       ! ... ONLY USE FOR MY2.5 *********************************************

       ! ----- TURBULENT KINETIC ENERGY ( q2 ) equations -----------------

	   shearP = 0.0E0; buoycP = 0.0E0; xc3 = 0.0

       ! ... Calculate shear & buoyancy source terms
       DO k = k1s+1, kms

         ! ... Calculate density  gradients @ time n
         deltaz(k) = 0.5 * (hp  (k-1,l) + hp  (k,l))
         rhoavg(k) = 0.5 * (rhop(k-1,l) + rhop(k,l)) + 1000. 
         drhodz(k) =       (rhop(k-1,l) - rhop(k,l))/deltaz(k)
         N2(k)     = - g / rhoavg(k) * drhodz (k)

         ! ... Evaluate shear           
         dudz(k)  = 0.5*( up(k-1,l)+up(k-1,lWC(l)) -   &
         &                up(k  ,l)-up(k  ,lWC(l)) ) / deltaz(k)
         dvdz(k)  = 0.5*( vp(k-1,l)+vp(k-1,lSC(l)) -   &
         &                vp(k  ,l)-vp(k  ,lSC(l)) ) / deltaz(k)

         ! ... Length scale limitation from Galperin et al (1988) 
         IF (N2(k)>0.0E0) xl(k)=MIN(xl(k),DSQRT(0.56*q2p(k,l)/N2(k)))
 
         ! ... Calculate production of TKE @ interfaces 
         ShearP(k)=  Av(k,l)*( dudz(k) **2. + dvdz(k)**2. )
         BuoycP(k)= -Dv(k,l)*( N2 (k)                     ) 

         ! ... Set parameter xc3 & N2i according to sign of stability
         SELECT CASE ( iturb ) 
         CASE (3,6)   ! For models with xc3m > 0
         IF ( N2(k) < 0.0 ) THEN; N2i(k) = 0.0; N2j(k) = 0.0; xc3(k) = xc3p; 
                            ELSE; N2i(k) = 1.0; N2j(k) = 1.0; xc3(k) = xc3m; ENDIF
         CASE DEFAULT ! For models with xc3m < 0;
         IF ( N2(k) < 0.0 ) THEN; N2i(k) = 0.0; N2j(k) = 1.0; xc3(k) = xc3p; 
                            ELSE; N2i(k) = 1.0; N2j(k) = 0.0; xc3(k) = xc3m; ENDIF
         ENDSELECT

       END DO
	   
       ! ... Bottom boundary condition ...............................
       ustarb = cd  * ( (0.5*(u(kms,l) + u(kms,lWC(l))))**2                 &          
       &             +  (0.5*(v(kms,l) + v(kms,lSC(l))))**2 )
 
       ! ... Surface boundary condition ..............................
       usurf  = 0.5*(up(k1u(i,j),l) + up(k1u(i-1,j),lWC(l)) )           
       vsurf  = 0.5*(vp(k1v(i,j),l) + vp(k1v(i,j-1),lSC(l)) ) 
       ustars = cdw(i,j)*rhoair * ((uair(i,j)-usurf)**2.+     &
                                   (vair(i,j)-vsurf)**2.)/1000.


       ! *****  TURBULENT KINETIC ENERGY ( q2 ) equations *******************

       ! ... Form bounds for array definitions & initialize arrays
       aaT = 0.0; dsT = 0.0; dcoeff = 0.0

       ! ... Form diffusion coefficients at cell centers (evaluated at n) 
       dcoeff (k1s:kms)= (Av(k1s:kms,l)+Av(k1s+1:kms+1,l))/2./xsk  
   
       ! ... Form tridiagonal matrix [aa] ...............................
       DO k = k1s+1,kms
            aaT(3,k) = -dcoeff(k  )/(hp(k  ,l)*deltaz(k));
            aaT(1,k) = -dcoeff(k-1)/(hp(k-1,l)*deltaz(k));
            IF (k == k1s+1) aaT(1,k) = 0.0
            IF (k == kms  ) aaT(3,k) = 0.0
            aaT(2,k) = 3./twodt1 - aaT(1,k   ) - aaT(3,k   )    +            &    
            &            ec1*q2p(k,l)**ec2*(q2lp(k,l)**ec3) -                &
            &            buoycP(k) * N2i(k) / q2p(k,l)
       ENDDO                   

       !.....Form r.h.s. matrix [ds_t] (Pressumes that production = dissipation
       !     at boundaries & hence, shearP and buoycP do not contribute to the 
       !     rhs at the boundaries)
       DO k = k1s+1, kms
          dsT(k) = 4.* q2p (k,l   )/twodt1  -        &
                       q2pp(k,l   )/twodt1  +        &
                       shearP(k) + buoycP(k) * (1.-N2i(k))
       END DO
						        
       !Flux boundary conditions -> Zero flux. No changes to rhs needed !NBC

       !.....Solve tridiagonal system for vertical distribution of TKE.
       CALL TridT (aaT, dsT, sal1T, k1s+1, kms, kms+1, nwlayers-1)    
       q2(k1s+1:kms,l) = sal1T(1:nwlayers-1)
                  
       ! ... Define boundary values for TKE
       q2(kms+1,l   ) = ustarb / (xcnu)**2.                 
       q2(k1s  ,l   ) = ustars / (xcnu)**2.      
	   
       ! ****  EQUATIONS for GENERIC PARAMETER PSI ( q2l ) -------------

       ! ... Initialize arrays
       dcoeff = 0.0; aaT = 0.0; dsT = 0.0

       ! ... Form diffusion coefficients (evaluated at previous time step n) 
       ! for turb. quantities, defined at pressure points (i.e. cell centers)
       ! dcoeffS stands for diffussion coefficient at center of surface cell and
       ! dcoeffB stands for diffussion coefficient at center of bottom cell 
       ! - both of them are needed when estimating flux at top and bottom 
       ! boundaries. They are calculated by linear interpolation
       dcoeff (k1s:kms)= (Av(k1s:kms,l)+Av(k1s+1:kms+1,l))/2./xsp  
       dcoeffS = dcoeff(k1s  ) ! canopies 
       dcoeffB = dcoeff(kms  ) ! canopies
       !dcoeffS = (Av(k1s,l)*(hp(k1s,l)-z0s)+Av(k1s+1,l)*z0s)/hp(k1s,l)/xsp ! canopies 
       !dcoeffB = (Av(kms,l)*(hp(kms,l)-z0b)+Av(kms+1,l)*z0b)/hp(kms,l)/xsp ! canopies

       ! ... Form wall functions (only needed if iturb = 7 )
       SELECT CASE ( iturb ) 
       CASE (3)
         DO k = k1s+1,kms
           ! ... Blumberg et al. 1992 - for open channel flow
           xfwall(k) = 1. + (1.33*(xl(k)/(kappa*zfromb(k)))**2.+                &
           &                 0.25*(xl(k)/(kappa*zfromt(k)))**2.)
         END DO
       CASE DEFAULT
         xfwall = 1.0
       ENDSELECT

       ! ... Form tridiagonal matrix [aa] ...............................
       DO k = k1s+1,kms
          aaT(3,k) = -dcoeff(k  )/(hp(k  ,l)*deltaz(k));
          aaT(1,k) = -dcoeff(k-1)/(hp(k-1,l)*deltaz(k));
          IF (k == k1s+1) aaT(1,k) = 0.0
          IF (k == kms  ) aaT(3,k) = 0.0
          aaT(2,k) = 3./twodt1 - aaT(1,k   ) - aaT(3,k   )    +                &    
         &         (-buoycP(k)*N2j(k)*xc3(k) +                                 &
         &         rc1*(q2p(k,l)**rc2)*(q2lp(k,l)**rc3)*xc2*xfwall(k)          &
         &         )/q2p(k,l)
       ENDDO  
 
       !.....Form r.h.s. matrix [ds_t].....................................
       DO k = k1s+1, kms
          dsT(k) = 4.* q2lp (k,l)/twodt1         -                            & 
          &            q2lpp(k,l)/twodt1         +                            &
          &           (xc1   *shearP(k)+                                      &
          &            xc3(k)*buoycP(k)*(1.-N2j(k)))*                         &
          &            q2lp(k,l)/q2p(k,l)        
       ENDDO
	   
       ! ... Form PSI fluxes at surface & bottom  
       q2s     = (ustars / (xcnu)**2. + q2p(k1s+1,l))/2.
       q2b     = (ustarb / (xcnu)**2. + q2p(kms,l  ))/2.
       zs      = hp (k1s,l  )/2. - z0s 
       zb      = hp (kms,l  )/2. - z0b 
       fps     =-xn*dcoeffS*(xcnu**xp)*(q2s**xm)*(kappa**xn)*(zs**(xn-1.))
       fpb     = xn*dcoeffB*(xcnu**xp)*(q2b**xm)*(kappa**xn)*(zb**(xn-1.))

       ! ... Introduce changes in ds_t to account for flux boundary conditions
       dsT(k1s+1) = dsT(k1s+1) + fps / deltaz(k1s+1)                         ! NBC
       dsT(kms  ) = dsT(kms  ) - fpb / deltaz(kms  )                         ! NBC
       
       !.....Solve tridiagonal system for vertical distribution of PSI
       CALL TridT (aaT, dsT, sal1T, k1s+1, kms, kms+1, nwlayers-1)

       !.....Define PSI at next time step
       q2l(k1s+1:kms,l) = sal1T(1:nwlayers-1)

       ! .... PSI boundary values at next time step
       q2s     = ustars / (xcnu)**2.
       q2b     = ustarb / (xcnu)**2. 
       q2l(k1s  ,l  ) =  (xcnu**xp)* (q2s**xm) * ((kappa*z0s)**xn)
       q2l(kms+1,l  ) =  (xcnu**xp)* (q2b**xm) * ((kappa*z0b)**xn)

       ! ****  LIMIT VALUES Of TKE (q2) & GENERIC PARAMETER PSI ( q2l ) ------------- 
       SELECT CASE ( iturb ) 
        CASE (3) ! k-kl model
          DO k = k1s,kms+1
            q2(k,l) = MAX( xkmin, q2(k,l)) 
            limit_val = 1.e6
            IF ( N2(k) > 0.0 ) &
             limit_val = (0.56**(xn/2.))*(xcnu**xp)* & 
             &           (q2(k,l)**(xm+xn/2.))     * &
             &           (DSQRT(N2(k))**(-xn)  );
            q2l(k,l)=MAX(xpmin,MIN(q2l(k,l),limit_val))	      
          END DO      
        CASE DEFAULT ! All other 2-Equation models
          DO k = k1s,kms+1
            q2(k,l) = MAX( xkmin, q2(k,l)) 
            limit_val = -1.e6
            IF ( N2(k) > 0.0 ) &
              limit_val = (0.56**(xn/2.))*(xcnu**xp)* & 
              &           (q2(k,l)**(xm+xn/2.))     * &
              &           (DSQRT(N2(k))**(-xn)  );
            q2l(k,l)=MAX(xpmin,MAX(q2l(k,l),limit_val))
          END DO
       END SELECT

	END DO; 

END SUBROUTINE solve_TKEandPSI_NBC

!***********************************************************************
SUBROUTINE tridT ( acoef, ds, sal, k1, km, km1, n )
!***********************************************************************
!
!  Purpose: Tridiagonal matrix solver for scalar equation using
!           the double-sweep method
!
!  Revisions:
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!   3/7/00           F.F. Rueda        Original f90 code
!
!-----------------------------------------------------------------------

   !.....Dimensioning parameter.....
   INTEGER, PARAMETER :: kmax = 500

   !.....Arguments.....
   INTEGER, INTENT(IN) :: k1, km, km1, n
   REAL(real_G1), DIMENSION(km), INTENT(INOUT)  :: ds
   REAL(real_G1), DIMENSION(n),  INTENT(INOUT)  :: sal
   REAL(real_G1), DIMENSION(3,km1), INTENT(IN)  :: acoef

   !.....Local variables.....
   INTEGER :: k, kk
   REAL(real_G1), DIMENSION(kmax) :: a, b, c, d, e, f

   ! Note: n = number of 3-d layers (also number of unknowns)

   !.....Load diagonals of coefficient matrix into
   !     1-d arrays and rename r.h.s. vector.....
   k = 0
   DO kk = k1, km
      k = k + 1
      a(k) = acoef(1,kk)
      b(k) = acoef(2,kk)
      c(k) = acoef(3,kk)
      d(k) = ds(kk)
   END DO

   !.....Initialize for forward sweep.....
   e(1) = -c(1)/b(1)
   f(1) =  d(1)/b(1)

   !.....Forward sweep (solve for  e  and  f  vectors).....
   IF(n == 2) GO TO 1
   DO k = 2, n-1
      e(k) = -c(k)/(b(k)+a(k)*e(k-1))
      f(k) = (d(k)-a(k)*f(k-1))/(b(k)+a(k)*e(k-1))
   END DO

   !.....Compute scalar in bottom layer.....
 1 sal(n) = (d(n)-a(n)*f(n-1))/(b(n)+a(n)*e(n-1))

   !.....Backward sweep (solve for scalar vector).....
   DO k = n-1, 1, -1
      sal(k) = e(k) * sal(k+1) + f(k)
   END DO

END SUBROUTINE tridT

!***********************************************************************
 SUBROUTINE Initialize2EqTVars
!***********************************************************************
!
!  Purpose: To define initial conditions for turbulent quantities.
!
!-----------------------------------------------------------------------

   ! ... Local variables
   INTEGER :: i,j,k,l
   INTEGER :: kms, k1s
   REAL    :: zfromb0, zfromt0, htot
   REAL, DIMENSION (km1) :: mixl, zfromb, zfromt

   CALL ClosureParameters

   SELECT CASE (iturb)
   
   CASE (1,2) ! Mellor-Yamada formulation -----------------------

     q2   = q2_min; 
     q2p  = q2_min; 
     q2pp = q2_min;

     DO l = 1, lm
       ! ... 3D-(i,j) indexes for l
       i = l2i(l); 
       j = l2j(l);
       ! Calculate mixing length 
       kms = kmz(i,j); 
       k1s = k1z(i,j); 
       htot = SUM(hp(:,l))
       IF ( kms > k1s ) THEN
          ! Compute the array of vertical distances from the bottom
          ! of the water column to the top of each layer
          zfromb0 = 0.0
          DO k = kms, k1s+1, -1
              zfromb0   = zfromb0 + hp(k,l)
              zfromb(k) = zfromb0
          END DO
          ! Compute the array of vertical distances from the top
          ! of the water column to the top of each layer
          zfromt0 = 0.0
          DO k = k1s+1, kms
              zfromt0   = zfromt0 + hp(k-1,l)
              zfromt(k) = zfromt0
          END DO
          DO k = k1s+1, kms
            mixl(k) = kappa*zfromt(k)*SQRT(MAX(1.-(zfromt(k)/htot),0.0E0))
            q2l(k,l) = q2(k,l)*mixl(k)
          END DO
          q2l(k1s,l) = 0.0; q2l(kms+1,l) = 0.0;
       END IF
     END DO

     q2l   = q2l_min; 
     q2lp  = q2l; 
     q2lpp = q2l;

   CASE DEFAULT ! GLS model of Burchard ------------------------------------------

     q2   = xkmin ; 
     q2p  = xkmin ; 
     q2pp = xkmin ;

     DO l = 1, lm
       ! ... 3D-(i,j) indexes for l
       i = l2i(l); 
       j = l2j(l);
       ! Calculate mixing length 
       kms = kmz(i,j); 
       k1s = k1z(i,j); 
       htot = SUM(hp(:,l))
       IF ( kms > k1s ) THEN
          ! Compute the array of vertical distances from the bottom
          ! of the water column to the top of each layer
          zfromb0 = 0.0
          DO k = kms, k1s+1, -1
              zfromb0   = zfromb0 + hp(k,l)
              zfromb(k) = zfromb0
          END DO
          ! Compute the array of vertical distances from the top
          ! of the water column to the top of each layer
          zfromt0 = 0.0
          DO k = k1s+1, kms
              zfromt0   = zfromt0 + hp(k-1,l)
              zfromt(k) = zfromt0
          END DO
          DO k = k1s+1, kms
            mixl(k) = kappa*zfromt(k)*SQRT(MAX(1.-(zfromt(k)/htot),0.0E0))
            q2l(k,l) = (xcnu**xp)*(q2(k,l)**xm)*(mixl(k)**xn)
          END DO
          q2l(k1s,l)   = xpmin; 
		  q2l(kms+1,l) = xpmin;
       END IF
     END DO

     q2l   = xpmin;
     q2lp  = q2l; 
     q2lpp = q2l;

   END SELECT

 END SUBROUTINE Initialize2EqTVars

!************************************************************************
SUBROUTINE ClosureParameters
!************************************************************************
!
!  Purpose: Sets the closure parameters for vertical mixing routines
!           Called from subroutine init in module procedures
!
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!  02/21/03          F.J. Rueda        Original f90 code
!
!------------------------------------------------------------------------

  ! ... Fundamental parameters & combinations for the quasi-equilibrium 
  !     stability functions of Kantha & Clayson (1994). They are used
  !     in all cases

  xcnu= 0.5544
  A_1 = 0.92
  A_2 = 0.74
  B_1 = 16.6
  B_2 = 10.1
  E_1 = 1.80 
  E_2 = 1.33
  E_3 = 0.25
  C_1 = 0.08
  C_2 = 0.70
  C_3 = 0.20
  Sq  = 0.20
  t_1 = A_2 * (1.-6.*A_1/B_1)
  t_2 = 3.*A_2*(6.*A_1+B_2*(1.- C_3))
  t_3 = B_1**(-1./3.)
  t_4 = 9.*A_1*(2.*A_1+A_2*(1.-C_2)) 
  t_5 = 9.*A_1*A_2

  ! ... Constants used in two-equations model (Generalized Length
  !     Scale formulation of Burchard et al)
  SELECT CASE (iturb)

  CASE (3) ! k-kl

    PRINT *, '************************************************'
    PRINT *, '   Vertical mixing : k-kl closure model         '
    PRINT *, '************************************************'

    xp = 0.0
    xm = 1.0
    xn = 1.0
    xsk = 2.44
    xsp = 2.44
    xc1 = 0.9
    xc2 = 0.5
    xc3p = 1.0
    xkmin = 5.0e-6
    xpmin = 1.0e-8
    ! fwall is hardwired in the solution routines - not constant
    xc3m = 2.5300

  CASE (4) ! k-epsilon

    PRINT *, '************************************************'
    PRINT *, '   Vertical mixing : k-e closure model          '
    PRINT *, '************************************************'

    xp = 3.0
    xm = 1.5
    xn = -1.0
    xsk = 1.0
    xsp = 1.3
    xc1 = 1.44
    xc2 = 1.92
    xc3p = 1.0
    xkmin = 7.6e-6
    xpmin = 1.0e-12
    !xkmin = q2_min / 2.
    !xpmin = q2l_min / 2.
    fwall = 1.0
    xc3m = -0.41

  CASE (5) ! k-omega

    PRINT *, '************************************************'
    PRINT *, '   Vertical mixing : k-w closure model          '
    PRINT *, '************************************************'

    xp = -1.0
    xm = 0.5
    xn = -1.0
    xsk = 2.0
    xsp = 2.0
    xc1 = 0.555
    xc2 = 0.833
    xc3p = 1.0
    xkmin = 7.6e-6
    xpmin = 1.0e-12
    fwall = 1.0
    xc3m = -0.580

  CASE (6) ! Generic Length Scale model

    PRINT *, '************************************************'
    PRINT *, '   Vertical mixing : GLS closure model          '
    PRINT *, '************************************************'

    xp = 2.0
    xm = 1.0
    xn = -0.67
    xsk = 0.8
    xsp = 1.07
    xc1 = 1.00
    xc2 = 1.22
    xc3p = 1.0
    xkmin = 7.6e-6
    xpmin = 1.0e-12
    fwall = 1.0
    xc3m =  0.100

  END SELECT

END SUBROUTINE ClosureParameters

!***********************************************************************
SUBROUTINE settrap_2EqTVars
!***********************************************************************
!
!  Purpose: To setup the arrays at the  n  and  n+1/2  time levels
!           for use in the first iteration of the  trapezoidal step.
!           q2 and q2l at next time level are only solved once 
!           in a iteration cycle. 
!
!  Revisions:
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!   3/21/00          F.J. Rueda        Original f90 code
!
!-----------------------------------------------------------------------

   INTEGER :: i,j,k,l,k1s,kms

   DO l = 1,lm

     ! ... 3D-(i,j) indexes for l
     i = l2i(l); j = l2j(l);

     ! ... Top & bottom cells 
     kms = kmz(i,j); k1s = k1z(i,j);     

     DO k = k1, kms

       q2pp (k,l) = q2p (k,l)
       q2lpp(k,l) = q2lp(k,l)    
       q2p  (k,l) = 0.5*(q2 (k,l)+q2pp (k,l))
       q2lp (k,l) = 0.5*(q2l(k,l)+q2lpp(k,l))

     ENDDO

     ! ... Define values at subsurface if wetting occurs
     k = k1s; 
     IF ( hpp(k,l) <= ZERO ) THEN
        q2lp(k+1,l)=q2lp(k+2,l);
        q2p (k+1,l)=q2p (k+2,l);
     ENDIF

  ENDDO


END SUBROUTINE settrap_2EqTVars


!***********************************************************************
SUBROUTINE settrap2_2EqTVars
!***********************************************************************
!
!  Purpose: To setup the arrays at the  n  and  n+1/2  time levels
!           for use in the first iteration of the  trapezoidal step.
!           q2 and q2l at next time level are only solved once 
!           in a iteration cycle. 
!
!  Revisions:
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!   3/21/00          F.J. Rueda        Original f90 code
!
!-----------------------------------------------------------------------

   INTEGER :: i,j,k,l,k1s,kms

   DO l = 1,lm

     ! ... 3D-(i,j) indexes for l
     i = l2i(l); j = l2j(l);

     ! ... Top & bottom cells 
     kms = kmz(i,j); k1s = k1z(i,j);     

     DO k = k1, kms
       q2p (k,l) = 0.5*(q2 (k,l)+q2pp (k,l))
       q2lp(k,l) = 0.5*(q2l(k,l)+q2lpp(k,l))
     ENDDO

     ! ... Redefine q2&q2l at subsurface cell if wetting occurs 
     !     from n+1/2(n) to n+1 
     k = k1s; 
     IF ( hpp(k,l) <= ZERO ) THEN
        q2lp(k+1,l)=q2lp(k+2,l);
        q2p (k+1,l)=q2p (k+2,l);
     ENDIF


  ENDDO

END SUBROUTINE settrap2_2EqTVars

!***********************************************************************
SUBROUTINE save_2EqTvars
!***********************************************************************
!
!  Purpose: To save solution of variables implicated in 2-Equation 
!           turbulence models
!
!  Revisions:
!    Date            Programmer        Description of revision
!    ----            ----------        -----------------------
!
!-----------------------------------------------------------------------
   
   INTEGER :: i,j,k,l,k1s,kms

   SELECT CASE (istep)
   CASE (1)   
    
     !q2pp  = q2p ; 
     !q2p   = q2  ;
     !q2lpp = q2lp; 
     !q2lp  = q2l ;

     DO l = 1,lm

       ! ... 3D-(i,j) indexes for l
       i = l2i(l); j = l2j(l);
       ! ... Top & bottom cells 
       k1s = k1z(i,j); 
	   kms = kmz(i,j);
	   
       DO k = k1s, kms
          q2pp (k,l) = q2p (k,l)
          q2p  (k,l) = q2  (k,l)
          q2lpp(k,l) = q2lp(k,l)
          q2lp (k,l) = q2l (k,l)
       ENDDO
		      
       ! ... Redo calculations if wetting occurs in 
       IF ( hpp(k1s,l) <= ZERO ) THEN
          q2lp(k1s+1,l)=q2lp(k1s+2,l);
          q2p (k1s+1,l)=q2p (k1s+2,l);
       ENDIF

     ENDDO

   CASE (2)       
 
     q2p  = q2
     q2lp = q2l


     DO l = 1,lm
       ! ... 3D-(i,j) indexes for l
       i = l2i(l); j = l2j(l);
       ! ... Top & bottom cells 
       k1s = k1z(i,j); 
	   kms = kmz(i,j);
	   
       DO k = k1s, kms
          q2p  (k,l) = q2  (k,l)
          q2lp (k,l) = q2l (k,l)
       ENDDO

       ! ... Redo calculations if wetting occurs in 
       IF ( hpp(k1s,l) <= ZERO ) THEN
          q2lp(k1s+1,l)=q2lp(k1s+2,l);
          q2p (k1s+1,l)=q2p (k1s+2,l);
       ENDIF

     ENDDO


   END SELECT
 
END SUBROUTINE save_2EqTvars

END MODULE si3d_Mixing
