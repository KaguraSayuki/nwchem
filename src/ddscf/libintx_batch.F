      subroutine lx_prepare(geom,basis,check)
      implicit none
#include "geom.fh"
#include "bas.fh"
#include "errquit.fh"
      integer geom,basis,nsh,q,l,np,nc,sphere,first,last,center
      logical check
      character*32 tag
      double precision r(3),charge,expo(10),coef(10)
      if (bit_size(nsh).ne.64)
     &   call errquit('LibintX requires 64-bit Fortran integers',0,0)
      if (.not.bas_numcont(basis,nsh))
     &    call errquit('LibintX shell count',0,BASIS_ERR)
      call lx_create(nsh,merge(1,0,check))
      do q=1,nsh
         if (.not.bas_continfo(basis,q,l,np,nc,sphere))
     &       call errquit('LibintX shell info',q,BASIS_ERR)
         if (l.lt.0.or.l.gt.1.or.nc.ne.1.or.sphere.ne.0) cycle
         if (np.lt.1.or.np.gt.size(expo)) cycle
         if (.not.bas_cn2bfr(basis,q,first,last))
     &       call errquit('LibintX shell range',q,BASIS_ERR)
         if (last-first+1.ne.2*l+1) cycle
         if (.not.bas_cn2ce(basis,q,center))
     &       call errquit('LibintX shell center',q,BASIS_ERR)
         if (.not.geom_cent_get(geom,center,tag,r,charge))
     &       call errquit('LibintX coordinates',q,GEOM_ERR)
         if (.not.bas_get_exponent(basis,q,expo))
     &       call errquit('LibintX exponents',q,BASIS_ERR)
         if (.not.bas_get_coeff(basis,q,coef))
     &       call errquit('LibintX coefficients',q,BASIS_ERR)
         call lx_shell(q,first,l,np,r,expo,coef)
      enddo
      call lx_ready()
      end

      subroutine lx_check_eri(basis,i,j,k,l,n,ref)
      implicit none
      integer basis,i,j,k,l,n,nmax,lenscr
      double precision ref(n)
      double precision, allocatable :: scr(:),buf(:)
      call int_mem_2e4c(nmax,lenscr)
      allocate(scr(lenscr),buf(nmax))
      call int_2e4c(basis,i,j,basis,k,l,lenscr,scr,nmax,buf)
      ref=buf(1:n)
      end

c     The ddscf callers use one noncanonical, scaled block at a time.
c     Both the native iterator and this prefix use the caller's ERI buffer.
      logical function lx_block_init(bra,i,j,ket,k,l,n,q,scale,
     &                               ls,scr,cap,eff)
      implicit none
      integer bra,ket,n,i(n),j(n),k(n),l(n),ls,cap,start,count
      double precision q(n),scr(ls),eff
      logical scale,pending,intb_init4c
      common /lx_block_state/ start,pending
      call lx_partition(n,i,j,k,l,q,cap,count)
      start=count+1
      pending=count.gt.0
      lx_block_init=.true.
      eff=1d0
      if (start.le.n) lx_block_init=intb_init4c(
     &    bra,i(start),j(start),ket,k(start),l(start),
     &    n-count,q(start),scale,ls,scr,cap,eff)
      end

      logical function lx_block_next(bra,i,j,ket,k,l,n,q,scale,
     &                   tol,canon,ia,ib,ic,id,eri,cap,nout,ls,scr)
      implicit none
      integer bra,ket,n,i(n),j(n),k(n),l(n),cap,nout,ls,start
      integer ia(cap),ib(cap),ic(cap),id(cap)
      double precision q(n),tol,eri(cap),scr(ls)
      external lx_check_eri
      logical scale,canon,pending,intb_2e4c
      common /lx_block_state/ start,pending
      if (pending) then
         call lx_emit(bra,start-1,i,j,k,l,q,tol,ia,ib,ic,id,eri,nout,
     &                lx_check_eri)
         pending=.false.
         lx_block_next=start.le.n
      else
         lx_block_next=intb_2e4c(
     &       bra,i(start),j(start),ket,k(start),l(start),
     &       n-start+1,q(start),scale,tol,canon,
     &       ia,ib,ic,id,eri,cap,nout,ls,scr)
      endif
      end
