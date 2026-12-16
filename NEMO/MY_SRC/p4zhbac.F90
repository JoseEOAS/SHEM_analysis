MODULE p4zhbac
   !!======================================================================
   !!                         ***  MODULE p4zhbac  ***
   !! TOP :   SHEM Compute the sources/sinks for Het Bacteria due to 
   !!          heterotrophy
   !!======================================================================
   !! History :   2024 (J.Valenti) adapted from E. Olson SMELT (p4zmeso)
   !!----------------------------------------------------------------------
#if defined key_pisces
   !!----------------------------------------------------------------------
   !!   'key_pisces'                               SHEM / PISCES bio-model
   !!----------------------------------------------------------------------
   !!   p4z_hbac       : Compute the sources/sinks for Het Bacteria grazing
   !!   p4z_hbac_init  : Initialization of Het Bacteria grazing the parameters 
   !!----------------------------------------------------------------------
   USE oce_trc         !  shared variables between ocean and passive tracers
   USE trc             !  passive tracers common variables 
   USE sms_pisces      !  Source Minus Sink variables
   USE p4zint          !  interpolation and computation of various fields
   USE prtctl_trc      !  print control for debugging
   USE iom             !  I/O manager
   USE p4zprod, ONLY: zz_rate_Si_ratio_flag!, zz_rate_Si_ratio_hbac
   USE trdtrc
   USE trd_oce
#if defined key_oxy
  USE p4zoxy
#endif
   IMPLICIT NONE
   PRIVATE

   PUBLIC   p4z_hbac              ! called in p4zbio.F90
   PUBLIC   p4z_hbac_init         ! called in trcsms_pisces.F90

   !! * Shared module variables
   REAL(wp) ::   zz_rate_HBac_R              !:
   REAL(wp) ::   zz_rate_HBac_flagPredSlope  !:
   REAL(wp) ::   zz_rate_HBac_flagHalfSat    !:
   REAL(wp) ::   zz_rate_HBac_eff            !:
   REAL(wp) ::   zz_frac_waste_FEB_NH           !:
   REAL(wp) ::   zz_frac_waste_FEB_DON          !waste fraction from HBac grazing small phyto to DON
   REAL(wp) ::   zz_frac_waste_FEB_PON          !waste fraction from HBac grazing small phyto to PON
   REAL(wp) ::   zz_frac_waste_FEB_BSi          !waste fraction from HBac grazing small phyto to Bsi
   REAL(wp) ::  zz_rate_hbac_Rm        ! Het Bacteria natural mort
   REAL(wp) ::  zz_frac_waste_BNM_NH   ! waste frac from Het Bacteria natural mort to NH
   REAL(wp) ::  zz_frac_waste_BNM_DON  ! waste frac from Het Bacteria natural mort to DON
   REAL(wp) ::  zz_frac_waste_BNM_PON  ! waste frac from Het Bacteria natural mort to PON
   REAL(wp) ::  zz_frac_waste_BNM_Bsi  ! waste frac from Het Bacteria natural mort to bSi
   REAL(wp), PUBLIC  ::   zz_rate_Si_ratio_hbac       !:
      
      
   !!* Substitution
#  include "top_substitute.h90"
   !!----------------------------------------------------------------------
   !! NEMO/TOP 3.3 , NEMO Consortium (2010)
   !! $Id: p4zhbac.F90 3160 2011-11-20 14:27:18Z cetlod $ 
   !! Software governed by the CeCILL licence (NEMOGCM/NEMO_CeCILL.txt)
   !!----------------------------------------------------------------------

CONTAINS

   SUBROUTINE p4z_hbac( kt, knt )
      !!---------------------------------------------------------------------
      !!                     ***  ROUTINE p4z_hbac  ***
      !!
      !! ** Purpose :   Compute the sources/sinks for Het Bacteria grazing
      !!
      !! ** Method  : - ???
      !!---------------------------------------------------------------------
      INTEGER, INTENT(in) ::   kt, knt ! ocean time step
      INTEGER  :: ji, jj, jk, jn
      CHARACTER (len=25) :: charout
      REAL(wp) :: zz_HBac_mort_flag, zz_Pflag, zz_Phbac, zz_was_NH, zz_HBac_eat, &
          zz_was_DON, zz_was_PON, zz_was_BSi     
      REAL(wp), POINTER, DIMENSION(:,:,:) :: het_growth_HBac
      REAL(wp), POINTER, DIMENSION(:,:,:,:) ::  ztrtra
      CHARACTER (len=20) :: strsms
      !!---------------------------------------------------------------------
      !
      IF( nn_timing == 1 )  CALL timing_start('p4z_hbac')
      
      CALL wrk_alloc( jpi, jpj, jpk, het_growth_HBac )
      IF( l_trdtrc ) THEN
         CALL wrk_alloc( jpi, jpj, jpk, jptra, ztrtra )  ! store fields before
         ztrtra(:,:,:,:)  = tra(:,:,:,:)
      ENDIF

      DO jk = 1, jpkm1
         DO jj = 1, jpj
            DO ji = 1, jpi
                zz_Pflag = trn(ji,jj,jk,jpphy)
                zz_Phbac = trn(ji,jj,jk,jphbc)
                zz_HBac_mort_flag = zz_rate_HBac_R * (zz_Pflag - zz_rate_HBac_flagPredSlope) &
                    / (zz_rate_HBac_flagHalfSat + zz_Pflag - zz_rate_HBac_flagPredSlope &
                    + epsilon(zz_rate_HBac_flagHalfSat)) &
                    * zz_Phbac * tgfunc(ji,jj,jk)
                zz_HBac_mort_flag = max(zz_HBac_mort_flag, 0.d0) 

                zz_was_NH = zz_frac_waste_FEB_NH * zz_HBac_mort_flag * &
                     (1-zz_rate_HBac_eff)
                zz_was_DON = zz_frac_waste_FEB_DON * zz_HBac_mort_flag * &
                     (1-zz_rate_HBac_eff)
                zz_was_PON = zz_frac_waste_FEB_PON * zz_HBac_mort_flag * &
                     (1-zz_rate_HBac_eff)
                zz_was_BSi = zz_frac_waste_FEB_BSi * zz_HBac_mort_flag * &
                     zz_rate_Si_ratio_flag ! all Si in grazed phyto directly to BSi but zero for flag
                zz_HBac_eat = zz_HBac_mort_flag * zz_rate_HBac_eff
                
               !   Update the arrays TRA which contain the biological sources and sinks
               tra(ji,jj,jk,jpnh4) = tra(ji,jj,jk,jpnh4) + zz_was_NH
               tra(ji,jj,jk,jpdon) = tra(ji,jj,jk,jpdon) + zz_was_DON
               tra(ji,jj,jk,jppon) = tra(ji,jj,jk,jppon) + zz_was_PON
               tra(ji,jj,jk,jphbc) = tra(ji,jj,jk,jphbc) + zz_HBac_eat
               tra(ji,jj,jk,jpphy) = tra(ji,jj,jk,jpphy) - zz_HBac_mort_flag
               tra(ji,jj,jk,jpdsi) = tra(ji,jj,jk,jpdsi) + zz_was_BSi
               het_growth_HBac(ji,jj,jk) = zz_HBac_eat
#if defined key_oxy
               tra(ji,jj,jk,jpo2) = tra(ji,jj,jk,jpo2) - zz_o2_proreg * zz_was_NH
#endif
            END DO
         END DO
      END DO

      IF( l_trdtrc ) THEN
         strsms="HBA_"
         DO jn = jp_pcs0, jp_pcs1
           CALL trd_trc( tra(:,:,:,jn)-ztrtra(:,:,:,jn), jn, strsms, kt )   ! save trends
         END DO
         CALL wrk_dealloc( jpi, jpj, jpk, jptra, ztrtra ) 
      END IF

      CALL iom_put( "HBAC", het_growth_HBac)
      CALL wrk_dealloc( jpi, jpj, jpk, het_growth_HBac )
      
      IF( nn_timing == 1 )  CALL timing_stop('p4z_hbac')
      !
   END SUBROUTINE p4z_hbac

   SUBROUTINE p4z_hbac_init

      !!----------------------------------------------------------------------
      !!                  ***  ROUTINE p4z_hbac_init  ***
      !!
      !! ** Purpose :   Initialization of Het Bacteria parameters
      !!
      !! ** Method  :   Read the nampishbac namelist and check the parameters
      !!      called at the first timestep (nittrc000)
      !!
      !! ** input   :   Namelist nampishbac
      !!
      !!----------------------------------------------------------------------

      NAMELIST/nampishbac/ zz_rate_HBac_R, zz_rate_HBac_flagPredSlope, &
         & zz_rate_HBac_flagHalfSat, zz_rate_HBac_eff, zz_frac_waste_FEB_NH, &
         & zz_frac_waste_FEB_DON, zz_frac_waste_FEB_PON, zz_frac_waste_FEB_BSi, & 
         & zz_rate_hbac_Rm, zz_frac_waste_BNM_NH,zz_rate_Si_ratio_hbac, &
         & zz_frac_waste_BNM_DON, zz_frac_waste_BNM_PON, zz_frac_waste_BNM_Bsi  
      INTEGER :: ios           ! Local integer output status for namelist read

      REWIND( numnatp_ref )    ! Namelist nampishbac in namelist_ref :  Het Bacteria 
      READ  ( numnatp_ref, nampishbac, IOSTAT = ios, ERR = 901)
901   IF( ios /= 0 ) CALL ctl_nam ( ios , 'nampishbac in reference namelist', lwp )

      REWIND( numnatp_cfg )    ! Namelist nampishbac in namelist_cfg : Het Bacteria 
      READ  ( numnatp_cfg, nampishbac, IOSTAT = ios, ERR = 902 )
902   IF( ios /= 0 ) CALL ctl_nam ( ios , 'nampishbac in configuration namelist', lwp )
      IF(lwm) WRITE ( numonp, nampishbac )


      IF(lwp) THEN                         ! control print
         WRITE(numout,*) ' ' 
         WRITE(numout,*) ' Namelist parameters for Het Bacteria grazing, nampishbac'
         WRITE(numout,*) ' ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
         WRITE(numout,*) '                zz_rate_HBac_R =', zz_rate_HBac_R
         WRITE(numout,*) '    zz_rate_HBac_flagPredSlope =', zz_rate_HBac_flagPredSlope
         WRITE(numout,*) '      zz_rate_HBac_flagHalfSat =', zz_rate_HBac_flagHalfSat
         WRITE(numout,*) '              zz_rate_HBac_eff =', zz_rate_HBac_eff
         WRITE(numout,*) '          zz_frac_waste_FEB_NH =', zz_frac_waste_FEB_NH
         WRITE(numout,*) '         zz_frac_waste_FEB_DON =', zz_frac_waste_FEB_DON
         WRITE(numout,*) '         zz_frac_waste_FEB_PON =', zz_frac_waste_FEB_PON
         WRITE(numout,*) '             FEB  refractory N =', 1.0_wp - &
                 & zz_frac_waste_FEB_NH-zz_frac_waste_FEB_DON-zz_frac_waste_FEB_PON
         WRITE(numout,*) '         zz_frac_waste_FEB_BSi =', zz_frac_waste_FEB_BSi
         WRITE(numout,*) '         zz_rate_Si_ratio_hbac =', zz_rate_Si_ratio_hbac
         WRITE(numout,*) '              zz_rate_hbac_Rm  =', zz_rate_hbac_Rm
         WRITE(numout,*) ' Natural zz_frac_waste_BNM_NH  =', zz_frac_waste_BNM_NH
         WRITE(numout,*) ' Natural zz_frac_waste_BNM_DON =', zz_frac_waste_BNM_DON
         WRITE(numout,*) ' Natural zz_frac_waste_BNM_PON =', zz_frac_waste_BNM_PON
         WRITE(numout,*) ' Natural zz_frac_waste_BNM_Bsi =', zz_frac_waste_BNM_Bsi
         WRITE(numout,*) ' Natural zz_frac_waste_BNM_Ref =', &
             & 1.0_wp-zz_frac_waste_BNM_NH-zz_frac_waste_BNM_DON-zz_frac_waste_BNM_PON
      ENDIF


   END SUBROUTINE p4z_hbac_init


#else
   !!======================================================================
   !!  Dummy module :                                   No bio-model
   !!======================================================================
CONTAINS
   SUBROUTINE p4z_hbac                    ! Empty routine
   END SUBROUTINE p4z_hbac
#endif 
   !!======================================================================
END MODULE p4zhbac
