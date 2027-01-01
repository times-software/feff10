!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Information about last revision of $RCSfile: yprep.f90,v $:
! $Revision: 1.6 $
! $Author: jorissen $
! $Date: 2011/11/18 02:13:31 $
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine yprep(iph0, nat, inclus, npot, iphat, rmax, rat)
  !    yprep is the same as xprep for negative idwopt
  !    simlifies calls in SCF and LDOS where DW factors should not enter
  use DimsMod, only: nphx=>nphu, istatx, nspx=>nspu, lx, nphasx, legtot, natxx, nclusx
  use constants

  use rotx
  use lnlm
  use xstruc

  implicit none

  integer, intent(in) :: iph0,nat
  integer, intent(in) :: iphat(natxx)
  real,    intent(in) :: rat(3,natxx),rmax

  integer, intent(out) :: inclus
  
  ! These are not used in this routine; are the intents correct???
  integer, intent(in) :: npot

  integer :: iphat2(natxx), izpair(0:2)
  real    :: rat2(3,natxx)
  real*8  :: ra(natxx)

  character*78 line

  ! Sigms is written in double precision.  these are the variables
  ! that it uses
  real*8 :: dtemp, dthet, drs, dsigsq, pair(3,0:2)
  real*8 :: sig2mx, sig2x(0:nphx,0:nphx)
  ! iwarn - needed to wrtite waqrning just one time
  integer iwarn
  save iwarn
  data  iwarn /0/
  logical,parameter :: WarnWhenClusterReducedInRadius = .false.  !Turn off these warnings -- not very helpful to the user anyway

  ! Added to satisfy implicit none:
  integer :: i,j,k,iat,iat1,iat2  ! Loop indecies
  integer :: lplus1,mplus1,icen
  
  real :: rr,rmax2,xbeta

  ! A prepared cluster is kept for each central potential. The SCF loop
  ! asks for the same clusters again at every energy point, and sorting
  ! the atoms and building the rotation matrices each time took about a
  ! fifth of its time.
  type kept_cluster
     integer :: nat = -1
     integer :: inclus
     real    :: rmax
     real*8  :: bytes
     real,    allocatable :: rat(:,:), xrat(:,:), xphi(:,:)
     integer, allocatable :: iphat(:), iphx(:)
     complex, allocatable :: drix(:,:,:,:,:,:)
  end type kept_cluster
  type(kept_cluster), allocatable, save :: kept(:)
  real*8, save :: keptbytes = 0.d0
  ! Clusters are kept while their rotation matrices fit in this many bytes.
  real*8, parameter :: keptlimit = 512.d6
  real*8 :: need
  logical :: same

  !  initialize geometrical arrays
  do i=1,nclusx
     do j=1,nclusx
        xphi(j,i) = zero
     enddo
     do j=1,3
        xrat(j,i) = zero
     enddo
     iphx(i) = 0
  enddo

  ! --- use the kept cluster if this one has the same atoms, central
  !     potential and radius
  if (.not.allocated(kept)) allocate(kept(0:nphx))
  same = .false.
  if (iph0.ge.0 .and. iph0.le.nphx) then
     if (kept(iph0)%nat.eq.nat .and. nat.ge.1) then
        if (kept(iph0)%rmax.eq.rmax) then
           same = all(kept(iph0)%iphat(1:nat).eq.iphat(1:nat)) .and.    &
                & all(kept(iph0)%rat(:,1:nat).eq.rat(:,1:nat))
        endif
     endif
  endif
  if (same) then
     inclus = kept(iph0)%inclus
     iphx(1:inclus) = kept(iph0)%iphx
     xrat(:,1:inclus) = kept(iph0)%xrat
     xphi(1:inclus,1:inclus) = kept(iph0)%xphi
     drix(:,:,:,:,1:inclus,1:inclus) = kept(iph0)%drix
     call xanlm(lx+1,lx+1)
     do iat2=1,nclusx
        do iat1=1,nclusx
           sigsqr(iat1,iat2) = zero
        enddo
     enddo
     return
  endif

  inclus = 0
  if(.not.WarnWhenClusterReducedInRadius) iwarn=1

  ! --- find the central atom, ipot=iph0 (iph0=0 for the absorbing atom)
  icen = 0
  do i=1,nat
     iphat2(i) = iphat(i)
     if (iphat(i).eq.iph0) then
        if (icen.eq.0) then
           icen = i
        elseif (iph0.eq.0) then
           call wlog('* * * ERROR!  More than one atom in the extended cluster has ipot=0')
           call wlog('      You may only have one central atom.')
           call wlog('      Stopping in xprep.')
           call par_stop('YPREP-1')
        endif
     endif
  enddo

  ! --- make sure central atom is at (0,0,0)
  do i=1,nat
     rat2(1,i) = rat(1,i)-rat(1,icen)
     rat2(2,i) = rat(2,i)-rat(2,icen)
     rat2(3,i) = rat(3,i)-rat(3,icen)
  enddo

  ! --- sort the atoms from extended cluster by distance from central
  !     atom.
  call atheap(nat, rat2, iphat2, ra) !KJ 7-09 disabled b/c inaccurate and annoying and redundant

  ! --- define cluster from extended cluster by as those closer than
  !     rmax to central atom
  inclus=0
  rmax2 = rmax**2
  NAT_LOOP: do i=1,nat
     rr = (rat2(1,i)**2 + rat2(2,i)**2 + rat2(3,i)**2)
     if (rr.gt.rmax2) then
        inclus = i-1
        exit NAT_LOOP
     endif
  enddo NAT_LOOP
  
  if (inclus.eq.0) inclus=nat

  ! --- sanity check size of cluster
  if (inclus.gt.nclusx) then
     if (iwarn.eq.0) then
        call wlog('* * * WARNING preparing cluster for FMS calculation.')
        write(line,400) inclus
400     format('      You specified a cluster of ', i3,' atoms for the FMS calculation.')
        call wlog(line)
        write(line,410)nclusx
        call wlog(line)
410     format('      This exceeds the hard wired limit of ', i3,' atoms.')
        write(line,420)nclusx
        call wlog(line)
420     format('      The cluster size was reset to ', i3,' and the calculation will continue.')
        iwarn = 1
     endif
     inclus = nclusx
  endif

  ! --- make the first few entries in xrat represent each of the
  !     unique potentials, sorting around the chosen center
  !     (iph0=0 for the absorbing atom)
  !     call sortat(iph0, inclus, npot, iphat2, iphx, rat2, xrat)
  do iat = 1, inclus
     iphx(iat) = iphat2(iat)
     xrat(1,iat) = real (rat2(1,iat))
     xrat(2,iat) = real (rat2(2,iat))
     xrat(3,iat) = real (rat2(3,iat))
  enddo



  ! --- Calculate and store rotation matrix elements and phi angles
  !     the k loop calculates the forward then the backward rotation
  !     for an atom pair (ij). k = 0-->forward, 1-->backward
  call rotint
  lplus1 = lx+1
  mplus1 = lx+1
  INCLUSI_LOOP: do  i=1,inclus
     INCLUSJ_LOOP: do j=1,inclus
        rr = (xrat(1,i)-xrat(1,j))**2 + (xrat(2,i)-xrat(2,j))**2      &
             &       + (xrat(3,i)-xrat(3,j))**2
        !         if (rr.gt.rdirec**2) goto 140

        call getang(nclusx, xrat, i, j, xbeta, xphi(i,j))
        if (i.eq.j) cycle INCLUSJ_LOOP
        do k=0,1
           if (k.eq.1) xbeta = (-1) * xbeta
           call rotxan(lplus1, mplus1, xbeta, i, j, k)
        enddo
     enddo INCLUSJ_LOOP
  enddo INCLUSI_LOOP

  ! --- calculate spherical harmonic normalization factors
  call xanlm(lplus1,mplus1)

  do iat2=1,nclusx
     do iat1=1,nclusx
        sigsqr(iat1,iat2) = zero
     enddo
  enddo

  ! --- keep this cluster for the next call with the same atoms
  if (iph0.ge.0 .and. iph0.le.nphx .and. nat.ge.1) then
     if (kept(iph0)%nat.ge.1) then
        keptbytes = keptbytes - kept(iph0)%bytes
        deallocate(kept(iph0)%rat, kept(iph0)%iphat, kept(iph0)%iphx)
        deallocate(kept(iph0)%xrat, kept(iph0)%xphi, kept(iph0)%drix)
        kept(iph0)%nat = -1
     endif
     need = 8.d0 * dble(size(drix,1)) * dble(size(drix,2)) *            &
          & dble(size(drix,3)) * dble(size(drix,4)) * dble(inclus)**2
     if (keptbytes + need .le. keptlimit) then
        allocate(kept(iph0)%rat(3,nat), kept(iph0)%iphat(nat))
        allocate(kept(iph0)%iphx(inclus), kept(iph0)%xrat(3,inclus))
        allocate(kept(iph0)%xphi(inclus,inclus))
        allocate(kept(iph0)%drix(-lx:lx,-lx:lx,0:lx,0:1,inclus,inclus))
        kept(iph0)%rat = rat(:,1:nat)
        kept(iph0)%iphat = iphat(1:nat)
        kept(iph0)%iphx = iphx(1:inclus)
        kept(iph0)%xrat = xrat(:,1:inclus)
        kept(iph0)%xphi = xphi(1:inclus,1:inclus)
        kept(iph0)%drix = drix(:,:,:,:,1:inclus,1:inclus)
        kept(iph0)%inclus = inclus
        kept(iph0)%rmax = rmax
        kept(iph0)%bytes = need
        kept(iph0)%nat = nat
        keptbytes = keptbytes + need
     endif
  endif

  return
end subroutine yprep
