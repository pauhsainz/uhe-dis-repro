C ================================================================
C CLEAN UHE DIS ANALYSIS CARD
C ================================================================
C Purpose:
C   Minimal analysis card for POWHEG/DIS inclusive comparisons.
C   It keeps only the observables that are currently useful for the
C   analytical-vs-POWHEG comparison and removes old paper-window,
C   detector/FASER, pion/kaon/neutron, and debug-range bookkeeping.
C
C Core observables filled after a common DIS phase-space selection:
C   sigtot, Q, Q2, bjx, inel, inel_log, xl, El, Eh, theta, theta_log, ptl, etal,
C   nuflux.
C   sigtotfull is a debugging/cross-check metric: it is filled for every
C   event with a valid dressed lepton, BEFORE the Q2/x/y/W/theta cuts
C   below are applied (matching the old, pre-cut 'sigtot' behaviour).
C   Compare sigtot vs sigtotfull to see how much cross section the
C   phase-space cuts are removing.
C
C Important conventions:
C   - The analysis always enforces the Q cut from powheg.input/powheg.input-save:
C       Q2 >= max(4 GeV^2, Qmin^2, #Q2min)
C     and, if provided:
C       Q2 <= #Q2max (preferred) or Qmax.
C     Qmax is ambiguous across production cards (some give a linear Q,
C     others give a value that is actually Q2 already, see the 100 TeV
C     example card).  When only Qmax is given, its order of magnitude is
C     compared against sqrt(sdis) and sdis to guess which one it is; the
C     chosen interpretation is always printed at init.
C     The physical cut (Q2hi_cut_patch) and the histogram booking edge
C     (Q2hi_book_patch = 1.001*Q2hi_cut_patch) are kept as two separate
C     numbers, so an event that just barely passes the cut is never
C     pushed onto/outside the outermost histogram bin edge by roundoff.
C   - In collider mode, El/Eh are reconstructed DIS collider-frame variables:
C       El_cmp = Elepton*(1-y) + Q2/(4*Elepton)
C       Eh_cmp = Elepton + Eproton - El_cmp
C     El is NOT bounded by Elepton alone for asymmetric beams (the
C     Q2/(4*Elepton) term can push it higher), so both El and Eh are
C     booked against the full energy budget ecm_hi_patch, not Elepton0
C     alone, to avoid silently dropping events (see overflow note below).
C   - theta/theta_log are the unfolded DIS lepton scattering angle:
C       cos(theta) = 1 - Q2/(2*Elepton*El_cmp)
C     No HEPEVT polar angle, no folding, no max(theta,floor) clamping.
C   - theta_log is booked from the exact kinematic lower edge implied by
C     Q2lo and Elepton:
C       theta_min = acos(1 - Q2lo/(2*Elepton^2))
C     to pi.  Therefore the histogram has no bins below the physical
C     theta threshold.
C   - Overflow handling: bookupeqbins/bookupeqlogbins book a FIXED set
C     of bins with no implicit under/overflow bin.  filld() silently
C     drops any entry whose value falls outside the booked [low,high]
C     range -- there is no warning and no error.  This is why every
C     booking edge here is deliberately set to a safe, physically wide
C     bound (or paired cut/book values, see Q2 above) rather than the
C     tightest value that "should" work: a tight edge plus an unlucky
C     tail event means quiet acceptance loss in that one histogram,
C     invisible unless you compare its integral against sigtot/sigtotfull.
C
C W cut (W^2 >= W2min, default W2min = 4 GeV^2):
C   ON by default (standard DIS validity requirement).  All lookups are
C   '#'-prefixed only -- these are new keys that do not exist in any
C   pre-existing card, and a bare (non-#) powheginput() lookup of a
C   totally absent key stops the run, so only the safe optional form
C   is ever used here.  To disable for a debug/comparison run, add to
C   powheg.input-save/powheg.input:
C       #analysis_Wcut 0
C   Optional override of the threshold:
C       #analysis_W2min 4
C   or:
C       #analysis_Wmin 2
C ================================================================

      subroutine init_hist
      implicit none

      include 'LesHouches.h'
      include 'pwhg_math.h'
      include 'nlegborn.h'
      include 'pwhg_kn.h'

      real * 8 theta_min_patch, sdis_patch, ecm_hi_patch,
     $     xmin_patch, Q2lo_patch, Q2hi_cut_patch, Q2hi_book_patch,
     $     W2min_patch, Mp_patch
      common /analysis_mode_patch/ theta_min_patch, sdis_patch,
     $     ecm_hi_patch, xmin_patch, Q2lo_patch, Q2hi_cut_patch,
     $     Q2hi_book_patch, W2min_patch, Mp_patch

      logical apply_w_cut_patch
      common /analysis_flags_patch/ apply_w_cut_patch

      real * 8, external :: powheginput

      real * 8 Elepton0, Eproton0, Mp, sdis
      real * 8 Qmin_card, Q2min_card, Qmax_card, Q2max_card
      real * 8 dist_as_Q, dist_as_Q2
      real * 8 Wmin_card, W2min_card, analysis_wcut
      real * 8 theta_costh_min, thmin, thmax
      real * 8 El_hi, Eh_lo, Eh_hi, Qhi
      integer NQ2, NbjxInel, NinelLinear, Ntheta
      logical fixed_target_init

      Mp = 0.938d0
      Mp_patch = Mp
      Elepton0 = powheginput("ebeam1")
      Eproton0 = powheginput("ebeam2")

      fixed_target_init = .false.
      if (powheginput("#fixed_target") .eq. 1d0) fixed_target_init =
     $     .true.
      if (powheginput("fixed_target") .eq. 1d0) fixed_target_init =
     $     .true.

      if (fixed_target_init) then
         sdis = Mp*Mp + 2d0*Mp*Elepton0
         ecm_hi_patch = 1.001d0*(Elepton0 + Eproton0)
         write(*,*) 'init_hist: fixed-target mode'
      else
         sdis = 4d0*Elepton0*Eproton0
         ecm_hi_patch = 1.001d0*(Elepton0 + Eproton0)
         write(*,*) 'init_hist: collider mode'
      endif
      sdis_patch = sdis

C --- Q2 lower cut: always enforce Q > 2 GeV and any stricter card cut.
C     Qmin/Qmax are core DIS-generation keys and are always present
C     (commented or active) in every production card, so the
C     #-then-bare lookup is safe.  Q2min/Q2max are new optional keys
C     that do NOT exist in any pre-existing card: only ever probe them
C     with the '#'-prefixed (non-aborting) lookup, never the bare
C     mandatory form, or init_hist would stop the run on any card that
C     predates this feature.
      Qmin_card = powheginput("Qmin")
      if (Qmin_card .lt. 0d0) Qmin_card = powheginput("#Qmin")
      Q2min_card = powheginput("#Q2min")

      Q2lo_patch = 4d0
      if (Qmin_card .gt. 0d0) Q2lo_patch =
     $     max(Q2lo_patch, Qmin_card**2)
      if (Q2min_card .gt. 0d0) Q2lo_patch =
     $     max(Q2lo_patch, Q2min_card)

C --- Q2 upper cut / booking edge.
C     Prefer an explicit Q2max card.  Otherwise Qmax is ambiguous across
C     production cards: some cards give a linear Q value, others (as in
C     the 100 TeV example card) give a value that is actually Q2.  Decide
C     by comparing log-distance to sqrt(sdis) (a Q-like scale) versus
C     sdis (a Q2-like scale), and always report which one was picked.
C
C     Q2hi_cut_patch is the physical cut used in the analysis(); the
C     histogram is booked out to a slightly wider Q2hi_book_patch so
C     that an event landing exactly on the cut edge is never pushed
C     onto/outside the outermost bin edge by floating-point roundoff
C     (this framework's filld silently drops out-of-range entries,
C     see header comment).
      Qmax_card = powheginput("Qmax")
      if (Qmax_card .lt. 0d0) Qmax_card = powheginput("#Qmax")
      Q2max_card = powheginput("#Q2max")

      Q2hi_cut_patch = max(1.01d0*Q2lo_patch, 1.001d0*sdis)

      if (Q2max_card .gt. Q2lo_patch) then
         Q2hi_cut_patch = Q2max_card
         write(*,*) 'init_hist: explicit Q2max card = ', Q2max_card
      else if (Qmax_card .gt. 0d0) then
         dist_as_Q  = abs(dlog10(Qmax_card/dsqrt(sdis)))
         dist_as_Q2 = abs(dlog10(Qmax_card/sdis))
         if (dist_as_Q .lt. dist_as_Q2) then
            Q2hi_cut_patch = Qmax_card**2
            write(*,*) 'init_hist: Qmax card = ', Qmax_card,
     $           ' is O(sqrt(s)); interpreted as Q (linear), Q2hi = ',
     $           Q2hi_cut_patch
         else
            Q2hi_cut_patch = Qmax_card
            write(*,*) 'init_hist: Qmax card = ', Qmax_card,
     $           ' is O(s); interpreted as Q2, Q2hi = ', Q2hi_cut_patch
         endif
         if (Q2hi_cut_patch .le. Q2lo_patch) Q2hi_cut_patch =
     $        max(1.01d0*Q2lo_patch, 1.001d0*sdis)
      endif

      Q2hi_book_patch = 1.001d0*Q2hi_cut_patch

      xmin_patch = max(1d-300, Q2lo_patch/sdis)

C --- Optional W cut.  Default is ON (standard DIS validity requirement
C     W^2 >= 4 GeV^2).  Set '#analysis_Wcut 0' to disable it for a
C     debug/comparison run.  Only the '#'-prefixed lookup is used since
C     this key does not exist in any pre-existing card.
      analysis_wcut = powheginput("#analysis_Wcut")
      apply_w_cut_patch = .true.
      if (analysis_wcut .eq. 0d0) apply_w_cut_patch = .false.

      W2min_patch = 4d0
      W2min_card = powheginput("#analysis_W2min")
      Wmin_card = powheginput("#analysis_Wmin")
      if (W2min_card .gt. 0d0) W2min_patch = W2min_card
      if (Wmin_card .gt. 0d0) W2min_patch = Wmin_card**2

C --- Exact lower edge for unfolded DIS theta.  This is what prevents
C     artificial/non-kinematic theta_log bins below threshold.
      theta_costh_min = 1d0 - Q2lo_patch/(2d0*Elepton0*Elepton0)
      if (theta_costh_min .gt. 1d0) theta_costh_min = 1d0
      if (theta_costh_min .lt. -1d0) theta_costh_min = -1d0
      thmin = dacos(theta_costh_min)
      thmax = pi
      theta_min_patch = thmin

      NQ2 = 61
      if (((sdis - Mp*Mp)/(2d0*Mp)) .gt. 1d7) then
         NbjxInel = 81
      else
         NbjxInel = 61
      endif
      Ntheta = 80
      NinelLinear = 100
C --- Energy ranges.
C     El_cmp = Elepton*(1-y) + Q2/(4*Elepton) is NOT bounded by Elepton
C     alone once beams are asymmetric (Eproton >> Elepton can push
C     El_cmp above Elepton via the Q2/(4*Elepton) term).  Book both El
C     and Eh against the full collider energy budget ecm_hi_patch
C     (as the original pre-clean card did) so no event that passes the
C     Q2/x/y cuts can silently overflow out of these histograms -- see
C     the overflow-handling note below.
      El_hi = ecm_hi_patch
      Eh_lo = 0d0
      Eh_hi = ecm_hi_patch
      Qhi = dsqrt(Q2hi_book_patch)

      write(*,*) 'init_hist: ebeam1, ebeam2 = ', Elepton0, Eproton0
      write(*,*) 'init_hist: sdis, sqrt(sdis) = ', sdis,
     $     dsqrt(sdis)
      write(*,*) 'init_hist: Q2lo, Q2hi_cut, Q2hi_book = ',
     $     Q2lo_patch, Q2hi_cut_patch, Q2hi_book_patch
      write(*,*) 'init_hist: xmin = ', xmin_patch
      write(*,*) 'init_hist: theta_min = ', theta_min_patch
      write(*,*) 'init_hist: W cut active = ', apply_w_cut_patch,
     $     ' W2min = ', W2min_patch

C --- Dump the resolved binning/cut parameters to a flat key/value file
C     so an external script (e.g. the analytical comparison) can read
C     the exact numbers actually used this run, instead of duplicating
C     these formulas independently and risking silent drift.  Plain
C     "key value" text, not JSON, to keep the Fortran write trivial.
      open(unit=87, file='pwhg_analysis_binning.dat',
     $     status='replace')
      write(87,'(a,1x,1pe24.16)') 'sdis', sdis
      write(87,'(a,1x,1pe24.16)') 'ecm_hi', ecm_hi_patch
      write(87,'(a,1x,1pe24.16)') 'Elepton0', Elepton0
      write(87,'(a,1x,1pe24.16)') 'Eproton0', Eproton0
      write(87,'(a,1x,1pe24.16)') 'Mp', Mp_patch
      write(87,'(a,1x,l1)')       'fixed_target', fixed_target_init
      write(87,'(a,1x,1pe24.16)') 'Q2lo', Q2lo_patch
      write(87,'(a,1x,1pe24.16)') 'Q2hi_cut', Q2hi_cut_patch
      write(87,'(a,1x,1pe24.16)') 'Q2hi_book', Q2hi_book_patch
      write(87,'(a,1x,i8)')       'NQ2', NQ2
      write(87,'(a,1x,1pe24.16)') 'xmin', xmin_patch
      write(87,'(a,1x,i8)')       'NbjxInel', NbjxInel
      write(87,'(a,1x,i8)')       'NinelLinear', NinelLinear
      write(87,'(a,1x,i8)')       'NinelLog', NbjxInel
      write(87,'(a,1x,1pe24.16)') 'theta_min', theta_min_patch
      write(87,'(a,1x,1pe24.16)') 'theta_max', thmax
      write(87,'(a,1x,i8)')       'Ntheta', Ntheta
      write(87,'(a,1x,1pe24.16)') 'El_hi', El_hi
      write(87,'(a,1x,1pe24.16)') 'Eh_lo', Eh_lo
      write(87,'(a,1x,1pe24.16)') 'Eh_hi', Eh_hi
      write(87,'(a,1x,l1)')       'apply_w_cut', apply_w_cut_patch
      write(87,'(a,1x,1pe24.16)') 'W2min', W2min_patch
      close(87)

      call inihists

C --- Core inclusive comparison observables.
      call bookupeqbins('sigtot', 1d0, 0d0, 1d0)
      call bookupeqbins('sigtotfull', 1d0, 0d0, 1d0)

      call bookupeqlogbins('Q', 100d0,
     $     dlog10(dsqrt(Q2lo_patch)), dlog10(Qhi))
      call bookupeqlogbins('Q2', dble(NQ2),
     $     dlog10(Q2lo_patch), dlog10(Q2hi_book_patch))

      call bookupeqlogbins('bjx', dble(NbjxInel),
     $     dlog10(xmin_patch), 0d0)
C --- y needs two complementary representations:
C     inel     : full physical 0<y<1 on a linear axis
C     inel_log : resolves the many-decade low-y UHE region
      call bookupeqbins('inel', 1d0/dble(NinelLinear),
     $     0d0, 1d0)
      call bookupeqlogbins('inel_log', dble(NbjxInel),
     $     dlog10(xmin_patch), 0d0)
      call bookupeqbins('xl', 1.001d0/20d0, 0d0, 1.001d0)
      call bookupeqbins('El', El_hi/64d0, 0d0, El_hi)
      call bookupeqbins('Eh', (Eh_hi-Eh_lo)/64d0, Eh_lo, Eh_hi)

      call bookupeqbins('theta', (thmax-thmin)/80d0, thmin, thmax)
      call bookupeqlogbins('theta_log', dble(Ntheta),
     $     dlog10(thmin), dlog10(thmax))

C --- Small set of useful lepton/beam diagnostics.
      call bookupeqbins('ptl', 0.5d0*dsqrt(sdis)/100d0,
     $     0d0, 0.5d0*dsqrt(sdis))
      call bookupeqbins('etal', 0.1d0, -10d0, 10d0)
      call bookupeqbins('nuflux', Elepton0/40d0,
     $     0d0, 1.001d0*Elepton0)

      end


      subroutine analysis(dsig0)
      implicit none

      include 'nlegborn.h'
      include 'hepevt.h'
      include 'pwhg_math.h'
      include 'LesHouches.h'
      include 'pwhg_kn.h'
      include 'pwhg_weights.h'

      real * 8 theta_min_patch, sdis_patch, ecm_hi_patch,
     $     xmin_patch, Q2lo_patch, Q2hi_cut_patch, Q2hi_book_patch,
     $     W2min_patch, Mp_patch
      common /analysis_mode_patch/ theta_min_patch, sdis_patch,
     $     ecm_hi_patch, xmin_patch, Q2lo_patch, Q2hi_cut_patch,
     $     Q2hi_book_patch, W2min_patch, Mp_patch

      logical apply_w_cut_patch
      common /analysis_flags_patch/ apply_w_cut_patch

      real * 8 dsig0
      real * 8 dsig(weights_max)
      real * 8, external :: phepdot, kt2, powheginput

      integer maxtrack
      parameter (maxtrack=2048)

      character * 6 WHCPRG
      common/cWHCPRG/WHCPRG

      logical ini
      data ini/.true./
      save ini

      logical fixed_target, recombination
      save fixed_target, recombination
      real * 8 Elepton, Eproton, sbeams
      save Elepton, Eproton, sbeams

      integer i,j,nlep,nlepton,nphoton,npartons,nunident
      integer ilepton(maxtrack), iphoton(maxtrack)
      integer pid_in, pid_out

      real * 8 plep(4,maxtrack), plis(4), ppis(4), q(4)
      real * 8 plephard(4)
      real * 8 El_hardest, El_cmp, Eh_cmp
      real * 8 Q2, x, y, xl, W2
      real * 8 theta, cos_theta_cmp
      real * 8 ptl, etal
      real * 8 dylph, detalph, dphilph, drlph

      dsig = 0d0
      call multi_plot_setup(dsig0, dsig, weights_max)

      if (ini) then
         if (WHCPRG(1:3) .eq. 'NLO') then
            write(*,*) '       NLO analysis'
         elseif (WHCPRG(1:3) .eq. 'LHE') then
            write(*,*) '       LHE analysis'
         elseif (WHCPRG(1:6) .eq. 'PYTHIA') then
            write(*,*) '       PYTHIA analysis'
         elseif (WHCPRG(1:6) .eq. 'HERWIG') then
            write(*,*) '       HERWIG analysis'
         endif

         Elepton = powheginput("ebeam1")
         Eproton = powheginput("ebeam2")

         fixed_target = (powheginput("#fixed_target") .eq. 1d0)
         if (.not. fixed_target) fixed_target =
     $      (powheginput("fixed_target") .eq. 1d0)

         recombination = (powheginput("#recombination") .eq. 1d0)
         if (.not. recombination) recombination =
     $      (powheginput("recombination") .eq. 1d0)

         if (fixed_target) then
            sbeams = 2d0*Elepton*Eproton + Eproton**2
         else
            sbeams = 4d0*Elepton*Eproton
         endif

         write(*,*) 'analysis: fixed_target = ', fixed_target
         write(*,*) 'analysis: recombination = ', recombination
         write(*,*) 'analysis: Elepton, Eproton = ', Elepton, Eproton
         write(*,*) 'analysis: sbeams = ', sbeams
         write(*,*) 'analysis: Q2 cut = ', Q2lo_patch, Q2hi_cut_patch
         write(*,*) 'analysis: W cut active = ', apply_w_cut_patch

         if (WHCPRG(1:3) .eq. 'NLO') then
            if (abs(4d0*ebmup(1)*ebmup(2)-sbeams) .gt. 1d-4) then
               write(*,*) 'analysis: inconsistent sbeams, aborting'
               stop
            endif
         endif

         ini = .false.
      endif

      nlep = 0
      nlepton = 0
      nphoton = 0
      npartons = 0
      nunident = 0
      pid_in = 0
      pid_out = 0
      plep = 0d0
      plis = 0d0
      ppis = 0d0
      plephard = 0d0

      if (WHCPRG(1:3) .eq. 'NLO' .or. WHCPRG(1:3) .eq. 'LHE'
     $     .or. WHCPRG(1:6) .eq. 'PYTHIA') then

         do i=1,nhep
            if (isthep(i) .eq. -1 .or. isthep(i) .eq. 21) then
               if (abs(idhep(i)) .le. 16 .and.
     $             abs(idhep(i)) .ge. 11) then
                  plis(1:4) = phep(1:4,i)
                  pid_in = idhep(i)
                  pid_out = sign(1,pid_in)*(abs(pid_in)-1)
               elseif (abs(idhep(i)) .le. 5 .or.
     $                 idhep(i) .eq. 21) then
                  ppis(1:4) = phep(1:4,i)
               else
                  stop 'analysis: wrong initial state'
               endif

            elseif (isthep(i) .eq. 1) then
               if (idhep(i) .eq. 22) then
                  nphoton = nphoton + 1
                  if (nphoton .le. maxtrack) iphoton(nphoton) = i
               endif

               if (pid_out .ne. 0) then
                  if (idhep(i) .eq. pid_out) then
                     nlepton = nlepton + 1
                     if (nlepton .le. maxtrack) ilepton(nlepton) = i
                  endif
               endif

               if (abs(idhep(i)) .ge. 11 .and.
     $             abs(idhep(i)) .le. 16) then
                  nlep = nlep + 1
                  if (nlep .le. maxtrack) plep(1:4,nlep) =
     $                 phep(1:4,i)
               elseif (abs(idhep(i)) .le. 9 .or. idhep(i) .eq. 21
     $              .or. abs(idhep(i)) .gt. 100) then
                  npartons = npartons + 1
               else
                  nunident = nunident + 1
               endif
            endif
         enddo
      else
         print*, 'analysis: wrong program ', WHCPRG
         stop
      endif

      if (nlepton .lt. 1) return
      if (nlep .lt. 1) stop 'analysis: wrong number of leptons'

      if (nlepton .gt. 1) call sortbypt(nlepton,ilepton(1:nlepton))

C --- Dressed lepton recombination.
      if (recombination) then
         do i=1,nlepton
            do j=1,nphoton
               if (abs(phep(4,iphoton(j))) .gt. 0d0) then
                  call getdydetadphidr(phep(1:4,ilepton(i)),
     $                 phep(1:4,iphoton(j)),dylph,detalph,
     $                 dphilph,drlph)
                  if (drlph .lt. 0.2d0) then
                     phep(1:4,ilepton(i)) = phep(1:4,ilepton(i))
     $                    + phep(1:4,iphoton(j))
                     phep(1:4,iphoton(j)) = 0d0
                  endif
               endif
            enddo
         enddo

         do i=2,nlepton
            if (abs(phep(4,ilepton(i))) .gt. 0d0) then
               call getdydetadphidr(phep(1:4,ilepton(1)),
     $              phep(1:4,ilepton(i)),dylph,detalph,
     $              dphilph,drlph)
               if (drlph .lt. 0.2d0) then
                  phep(1:4,ilepton(1)) = phep(1:4,ilepton(1))
     $                 + phep(1:4,ilepton(i))
                  phep(1:4,ilepton(i)) = 0d0
               endif
            endif
         enddo
      endif

      El_hardest = phep(4,ilepton(1))
      plephard(1:4) = phep(1:4,ilepton(1))

C --- Debugging/cross-check metric: every event with a valid dressed
C     lepton, before the Q2/x/y/W/theta phase-space cuts below.
      call filld('sigtotfull', 0.5d0, dsig)

C --- DIS invariants.
      q(:) = plis(:) - plephard(:)
      xl = plis(4)/ebmup(1)

      Q2 = -phepdot(q,q)
      if (Q2 .lt. Q2lo_patch) return
      if (Q2 .gt. Q2hi_cut_patch) return

      y = phepdot(ppis,q)/phepdot(ppis,plis)
      if (y .le. 0d0 .or. y .gt. 1d0) return

      x = Q2/(sbeams*y*xl)
      if (x .le. 0d0 .or. x .gt. 1d0) return

      if (apply_w_cut_patch) then
         W2 = Mp_patch**2 + Q2*(1d0/x - 1d0)
         if (W2 .lt. W2min_patch) return
      endif

C --- Comparison energies.
      if (fixed_target) then
         El_cmp = El_hardest
      else
         El_cmp = Elepton*(1d0-y) + Q2/(4d0*Elepton)
      endif
      Eh_cmp = Elepton + Eproton - El_cmp

      if (El_cmp .le. 0d0) return

C --- Unfolded DIS lepton scattering angle.  No folding, no HEPEVT fallback.
      cos_theta_cmp = 1d0 - Q2/(2d0*Elepton*El_cmp)

C --- Clamp only microscopic numerical roundoff; reject real out-of-domain
C     values instead of moving them into the histogram.
      if (cos_theta_cmp .gt. 1d0) then
         if (cos_theta_cmp .lt. 1d0 + 1d-10) then
            cos_theta_cmp = 1d0
         else
            return
         endif
      endif

      if (cos_theta_cmp .lt. -1d0) then
         if (cos_theta_cmp .gt. -1d0 - 1d-10) then
            cos_theta_cmp = -1d0
         else
            return
         endif
      endif

      theta = dacos(cos_theta_cmp)

      if (theta .lt. theta_min_patch) then
         if (theta .gt. theta_min_patch*(1d0-1d-10)) then
            theta = theta_min_patch
         else
            return
         endif
      endif
      if (theta .gt. pi) return

C --- Fill all kept histograms after the same cuts.
      call filld('sigtot', 0.5d0, dsig)

      call filld('Q', dsqrt(Q2), dsig)
      call filld('Q2', Q2, dsig)
      call filld('bjx', x, dsig)
      call filld('inel', y, dsig)
      call filld('inel_log', y, dsig)
      call filld('xl', xl, dsig)

      call filld('El', El_cmp, dsig)
      call filld('Eh', Eh_cmp, dsig)

      call filld('theta', theta, dsig)
      call filld('theta_log', theta, dsig)

      ptl = dsqrt(kt2(plephard(:)))
      call getrapidity(plephard(:), etal)
      call filld('ptl', ptl, dsig)
      call filld('etal', etal, dsig)
      call filld('nuflux', plis(4), dsig)

      end


      subroutine bookupeqlogbins(string,nbin,plow,phigh)
      implicit none
      character *(*) string
      real * 8 nbin,plow,phigh
      include 'pwhg_bookhist-multi.h'
      integer, parameter :: maxbins=400
      real * 8 xx(maxbins+1)
      integer i, n
C --- Each edge is computed directly from its own fractional position
C     (i-1)/n rather than by repeatedly adding a fixed increment, so
C     there is no accumulated drift and no ambiguity at the i=n+1
C     edge: xx(n+1) = 10**phigh exactly, by construction, every time.
C     The previous accumulating-loop-with-strict-">" exit test never
C     triggered at the intended edge (plow+inc*n equals phigh, and
C     "> 0" is false at exact equality), so it always ran one extra
C     iteration and booked n+1 bins with the top edge one full
C     bin-width past phigh.
      n = nint(nbin)
      if (n .lt. 1 .or. n .gt. maxbins) then
         write(*,*) 'bookupeqlogbins: bad nbin', nbin
         stop
      endif
      do i=1,n+1
         xx(i) = 10d0**(plow + (phigh-plow)*dble(i-1)/dble(n))
      enddo
      call bookup(string,n,xx)
      end


      subroutine getdydetadphidr(p1,p2,dy,deta,dphi,dr)
      implicit none
      include 'pwhg_math.h'
      real * 8 p1(*),p2(*),dy,deta,dphi,dr
      real * 8 y1,eta1,pt1,mass1,phi1
      real * 8 y2,eta2,pt2,mass2,phi2
      call getyetaptmass(p1,y1,eta1,pt1,mass1)
      call getyetaptmass(p2,y2,eta2,pt2,mass2)
      dy = y1-y2
      deta = eta1-eta2
      phi1 = atan2(p1(2),p1(1))
      phi2 = atan2(p2(2),p2(1))
      dphi = abs(phi1-phi2)
      dphi = min(dphi,2d0*pi-dphi)
      dr = dsqrt(deta**2+dphi**2)
      end


      function phepDot(p_A,p_B)
      implicit none
      real * 8 phepDot
      real * 8 p_A(4),p_B(4)
      phepDot = p_A(4)*p_B(4)-p_A(1)*p_B(1)
     $     -p_A(2)*p_B(2)-p_A(3)*p_B(3)
      end


      function kt2(p)
      implicit none
      real * 8 kt2, p(1:4)
      kt2 = p(1)**2 + p(2)**2
      end


      subroutine getrapidity(p,y)
      implicit none
      real * 8 p(4),y
      if (p(4) .gt. abs(p(3))) then
         y = 0.5d0*dlog((p(4)+p(3))/(p(4)-p(3)))
      else
         y = sign(1d100,p(3))
      endif
      end


      subroutine getyetaptmass(p,y,eta,pt,mass)
      implicit none
      real * 8 p(*),y,eta,pt,mass,pv
      pt = dsqrt(p(1)**2+p(2)**2)
      pv = dsqrt(pt**2+p(3)**2)

      if (p(4) .gt. abs(p(3))) then
         y = 0.5d0*dlog((p(4)+p(3))/(p(4)-p(3)))
      else
         y = sign(1d100,p(3))
      endif

      if (pv .gt. abs(p(3))) then
         eta = 0.5d0*dlog((pv+p(3))/(pv-p(3)))
      else
         eta = sign(1d100,p(3))
      endif

      mass = dsqrt(abs(p(4)**2-pv**2))
      end


      subroutine sortbypt(n,iarr)
      implicit none
      integer n,iarr(n)
      include 'hepevt.h'
      integer j,k
      real * 8 tmp,pt(nmxhep)
      logical touched

      do j=1,n
         pt(j)=dsqrt(phep(1,iarr(j))**2+phep(2,iarr(j))**2)
      enddo

      touched=.true.
      do while(touched)
         touched=.false.
         do j=1,n-1
            if(pt(j).lt.pt(j+1)) then
               k=iarr(j)
               iarr(j)=iarr(j+1)
               iarr(j+1)=k
               tmp=pt(j)
               pt(j)=pt(j+1)
               pt(j+1)=tmp
               touched=.true.
            endif
         enddo
      enddo
      end

