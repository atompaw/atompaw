!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  This module contains the following active subroutines:
!    pspolyn, psuspolyn, psbes, trunk
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

#if defined HAVE_CONFIG_H
#include "config.h"
#endif

Module paw_sub

   USE io_tools
   USE Globalmath
   USE gridmod

   IMPLICIT NONE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  Support routines for PAW calculations;
!     Several of these routines were written by Marc Torrent of CEA
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   CONTAINS
!******************************************************************************
! Pseudization routine: PSPOLYN
!  Pseudize a function with a polynom
!                   tfunc(r)=r^(l+1).Sum[Ci.r^2i]  0<=i<=np-1  if r<=rc
!                   tfunc(r)=func(r)                           if r>rc
!  Ci coefficients are returned
!******************************************************************************

 SUBROUTINE pspolyn(func,Ci,r,l,np,irc,n)

   INTEGER,INTENT(IN) :: irc,l,n,np
   REAL(8),INTENT(IN) :: func(n),r(n)
   REAL(8),INTENT(OUT) :: Ci(np)

   INTEGER :: i,j,np2
   REAL(8) :: rc,xx,y,scale
   REAL(8),ALLOCATABLE :: A(:,:),X(:)

   if (irc<3.or.irc>irc.or.irc>n-3) stop 'pspolyn: rc out of range'
   if (np<1) stop 'pspolyn: p out of range'

   allocate(A(np,np),X(np),stat=i)
   if (i/=0) stop 'allocation error in pspolyn'

   rc=r(irc);np2=np/2
   scale=(rc/(rc-r(irc-1)))**2 ! Scale to limit rounding error in linsol
   do i=1,np
    xx=r(i+irc-np2-1)/rc
    y=xx*xx
    A(i,1)=scale
    do j=2,np
     A(i,j)=A(i,j-1)*y
    enddo
    X(i)=scale*func(i+irc-np2-1)/(xx**(l+1))
   enddo

   call linsol(A,X,np,np,np,np)

   do i=1,np
    Ci(i)=X(i)/rc**(l+2*i-1)
   enddo

   deallocate(A,X)

 END SUBROUTINE pspolyn

!******************************************************************************
! Pseudization routine: PSUSPOLYN
!  Pseudize a function with a polynom
!                   tfunc(r)=r^(l+1).Sum[Ci.r^2i]  0<=i<=np-1  if r<=rc
!                   tfunc(r)=func(r)                           if r>rc
!      For i>3, Ci coefficients are computed so that to minimize
!      Fourier coefficients of pseudized function for q>qcut
!  Ci coefficients are returned
!******************************************************************************

 SUBROUTINE psuspolyn(func,Ci,r,l,np,irc,n,qcut)

   INTEGER,INTENT(IN) :: irc,l,n,np
   REAL(8),INTENT(IN) :: qcut
   REAL(8),INTENT(IN) :: func(n),r(n)
   REAL(8),INTENT(OUT) :: Ci(np)

   INTEGER,PARAMETER :: nq=2001
   INTEGER :: i,j,k,ip,iq,il,ix,ngl,lwork,info
   REAL(8) :: qh,rc,scale,yy(6,6),zz(6),bes,besp,bespp,wk(1)
   REAL(8),ALLOCATABLE :: Q(:,:),qq(:),gg(:)
   REAL(8),ALLOCATABLE :: rgl(:),wgl(:),wj(:)
   REAL(8),ALLOCATABLE :: MM(:,:),hh(:),BB(:,:),dd(:),xs(:),work(:)

   if (irc<3.or.irc>irc.or.irc>n-6) stop 'psuspolyn: rc out of range'
   if (np<4) stop 'psuspolyn: polynomial degree for pseudization was too small'

   allocate(Q(nq,np),qq(nq),gg(nq),stat=i)
   if (i/=0) stop 'allocation error in psuspolyn'

   il=l+1;rc=r(irc)

   qh=qcut/dfloat(nq-1)
   do iq=1,nq
    qq(iq)=0.5d0*qcut+qh*dble(iq-1)
   enddo

   ! Fourier transforms of the basis functions, Q(q,ip) = 4pi int_0^rc r^(2ip+l) j_l(qr) dr,
   ! by Gauss-Legendre quadrature on [0,rc]. (The power series of j_l used before alternates with
   ! terms growing like exp(q*rc) and loses all significant digits in double precision for q*rc >~ 30.)
   ! The integrand has about q*rc/pi oscillations on [0,rc]; ngl nodes integrate it to machine precision.
   ngl=64+nint(qq(nq)*rc)
   allocate(rgl(ngl),wgl(ngl),wj(ngl))
   call gauleg(0.d0,rc,rgl,wgl,ngl)
   Q(:,:)=0.d0
   do iq=1,nq
    do k=1,ngl
     call jbessel(bes,besp,bespp,l,0,qq(iq)*rgl(k))
     wj(k)=wgl(k)*bes
    enddo
    do ip=1,np
     Q(iq,ip)=4.d0*pi*sum(wj(:)*rgl(:)**(2*ip+l))
    enddo
   enddo
   deallocate(rgl,wgl,wj)

   yy(:,:)=0.d0;zz(:)=0.d0
   do i=1,6
    do j=1,6
     if (i==1.and.j==1) then
      yy(i,j)=12.d0
     else
      do k=1,12
       yy(i,j)=yy(i,j)+(r(irc+k-6)-rc)**(i+j-2)
      enddo
     endif
    enddo
   enddo
   do k=1,12
    zz(1)=zz(1)+func(irc+k-6)
   end do
   do i=2,6
    do k=1,12
     zz(i)=zz(i)+func(irc+k-6)*(r(irc+k-6)-rc)**(i-1)
    end do
   end do
   scale=1/(rc-r(irc-1))**3;yy=yy*scale;zz=zz*scale ! Scale to limit rounding error in linsol
   call linsol(yy,zz,6,6,6,6)
   zz(3)=2.d0*zz(3);zz(4)=6.d0*zz(4)

   do iq=1,nq
    gg(iq)=4.d0*pi*intjl(rc,qq(iq),zz,l)
   enddo

   ! Minimize int q^4 |sum_i Ci Q_i(q) + gg(q)|^2 dq over the q window (Simpson rule) with u, u', u'', u'''
   ! fixed at rc, as an equality-constrained least-squares problem solved by LAPACK DGGLSE.
   ! (Forming the normal equations, as done before, squares the condition number of this nearly
   ! linearly dependent monomial basis.) Basis written in t=r/rc: u = sum_i Ci' t^ix, Ci = Ci'/rc^ix,
   ! and the k-th derivative condition multiplied by rc^k, so that all matrix elements are of order 1.
   allocate(MM(nq,np),hh(nq),BB(4,np),dd(4),xs(np))
   do iq=1,nq
    scale=qh/3.d0*merge(1.d0,merge(4.d0,2.d0,mod(iq,2)==0),iq==1.or.iq==nq)  ! Simpson weight
    scale=sqrt(scale)*qq(iq)**2
    do ip=1,np
     MM(iq,ip)=scale*Q(iq,ip)/rc**(2*(ip-1)+il)
    enddo
    hh(iq)=-scale*gg(iq)
   enddo
   do ip=1,np
    ix=2*(ip-1)+il
    BB(1,ip)=1.d0
    BB(2,ip)=dble(ix)
    BB(3,ip)=dble(ix*(ix-1))
    BB(4,ip)=dble(ix*(ix-1)*(ix-2))
   enddo
   dd(1)=zz(1);dd(2)=zz(2)*rc;dd(3)=zz(3)*rc**2;dd(4)=zz(4)*rc**3
   call DGGLSE(nq,np,4,MM,nq,BB,4,hh,dd,xs,wk,-1,info)
   lwork=nint(wk(1));allocate(work(lwork))
   call DGGLSE(nq,np,4,MM,nq,BB,4,hh,dd,xs,work,lwork,info)
   if (info/=0) stop 'psuspolyn: DGGLSE failed'
   do ip=1,np
    Ci(ip)=xs(ip)/rc**(2*(ip-1)+il)
   enddo

   deallocate(MM,hh,BB,dd,xs,work,Q,qq,gg)

 END SUBROUTINE psuspolyn

!******************************************************************************
! Pseudization routine: PSBES
!  Pseudize a function with a sum of 2 Bessel functions
!                (following PHYS REV B 41,1227 (1990))
!                   tfunc(r)=[al(1)*jl(ql(1)*r)+al(2)*jl(ql(2)*r)]*r if r<=rc
!                   tfunc(r)=func(r)                                 if r>rc
!  al and ql coefficients are returned
!******************************************************************************

 SUBROUTINE psbes(func,al,ql,Grid,l,irc,n)

   INTEGER,INTENT(IN) :: irc,l,n
   REAL(8),INTENT(IN) :: func(n)
   REAL(8),INTENT(OUT) :: al(2),ql(2)
   TYPE(GridInfo),INTENT(IN) :: Grid

   INTEGER :: i
   REAL(8) :: alpha,beta,det,qr,jbes,jbesp,jbespp,rc
   REAL(8) :: amat(2,2),bb(2)

   rc=Grid%r(irc)

   beta=1.D0
   alpha=1.D0-Gfirstderiv(Grid,irc,func)*rc/func(irc)
   call solvbes(ql,alpha,beta,l,2)
   ql(1:2)=ql(1:2)/rc

   do i=1,2
    qr=ql(i)*rc
    call jbessel(jbes,jbesp,jbespp,l,2,qr)
    jbespp=2.d0*ql(i)*jbesp+jbespp*ql(i)*ql(i)*rc
    jbesp=jbes+jbesp*ql(i)*rc
    jbes=jbes*rc
    amat(1,i)=jbes
    amat(2,i)=jbespp
   enddo

   bb(1)=func(irc)
   bb(2)=Gsecondderiv(Grid,irc,func)

   det=amat(1,1)*amat(2,2)-amat(1,2)*amat(2,1)
   al(1)=(amat(2,2)*bb(1)-amat(1,2)*bb(2))/det
   al(2)=(amat(1,1)*bb(2)-amat(2,1)*bb(1))/det

 END SUBROUTINE psbes

 SUBROUTINE trunk(Grid,f,rstart,rend)
   TYPE (GridInfo), INTENT(IN) :: Grid
   REAL(8),  INTENT(INOUT) :: f(:)
   REAL(8),  INTENT(IN) :: rstart,rend

   INTEGER :: i,n
   REAL(8) :: r,delta,arg

   delta=rend-rstart

   DO i=1,Grid%n
      r=Grid%r(i)
      IF (r>rstart .AND. r<=rend) THEN
         arg=pi*(r-rstart)/delta
         f(i)=f(i)*(SIN(arg)/arg)**2
      ENDIF
      IF (r>rend) f(i)=0
   ENDDO
 END SUBROUTINE trunk

END MODULE paw_sub
