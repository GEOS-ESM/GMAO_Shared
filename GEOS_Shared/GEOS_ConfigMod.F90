!  GEOS_ConfigMod -- model configuration switches shared by the GEOSgcm_GridComp components.
!
!  Documentation of the switches: this header.
!
!  Three configurations of every component:
!     JASON  the legacy (v11, L72) settings
!     KROK   the newer per-component options at LM /= 72 (default MODEL_CONFIG). At L72 the base is always JASON.
!     LUGH   KROK plus SHOC-MF turbulence, no UW and SEQUENTIAL_PHYSICS 2
!  KROK and LUGH differ only in TRB (Lock-Louis vs SHOC-MF + EDMF), UW (new UW vs none) and SEQ (SEQUENTIAL_PHYSICS default 0 vs 2),
!  and in the settings that follow SHOC (PDFSHAPE, PDF_WQC_FULL, PDF_CQ_QSAT, EDMF_DOMF, SHALLOW_OPTION). For every other token LUGH
!  is folded into KROK (config_of never returns LUGH for them); only TRB and UW can report LUGH.
!  Shared by KROK and LUGH at LM /= 72:
!     HGT_SURFACE 0; hydrostatic FV3 with hord_mt 5 (unstretched, up to C720); NCAR_EFFGWORO 1.0 with NCAR_NRDG 16;
!     NCAR_ET_FAC_DTDTM 2.0 (code default of the NCAR background GWD, tuned on L137; JASON has NCAR_EFFGWBKG 0, so it does not act there);
!     RRTMGP radiation with SOLAR_LB_MAX_PASSES 10; GFDL_1M cloud settings (CNV_FRACTION_MIN/MAX/EXP 300/2000/0.7,
!     ICE_FRACTION_POLYNOMIAL RAW_MODIS); GFDL defaults c_paut_s 0.25, c_paut_u 0.75, use_rhc_cevap T, rhc_cevap 0.85, tau_l2v 450;
!     GFDL_MP_PLID 10 hPa top limit; onemsig_evap_mask default 7.
!  Level-dependent numerics are not config: n_zfilter (npz thresholds), GWD PGWV = NINT(32*LM/181).
!
!  AGCM.rc:
!     MODEL_CONFIG: JASON | KROK | LUGH     base configuration (default KROK). At L72 the base is always JASON.
!     JASON_CONFIG: gf_uw_trb               components that use the JASON settings   ('_' or ',' between tokens; a blank cannot be
!     KROK_CONFIG:  rad                     components that use the KROK settings     used: MAPL reads only the first word)
!     LUGH_CONFIG:  trb_uw                  components that use the LUGH settings (only TRB, UW are distinct; others fold to KROK)
!     The lists also apply at L72 and override the base. A token named in two lists stops the run.
!     SEQUENTIAL_PHYSICS: explicit value wins (config_seq); default 2 if TRB is LUGH and SHOC-MF is on, else 0.
!       A value > 0 outside LUGH SHOC prints a warning (not yet verified).
!
!  Tokens:
!     DYN  FV3 dynamics   (hydrostatic, fv_sg_adj, n_sponge, hord_mt, REMAP_FIX)
!     SFC  HGT_SURFACE default: JASON 0, KROK 50 m, LUGH 0
!     TRB  turbulence     (JASON: legacy PBL_SC/Beljaars/Louis/Lock parameter sets, PBLHT_OPTION 4, SMTH_HGT 0, CAP_*DIS 0; LUGH: SHOC-MF)
!     GF   deep convection (JASON: legacy GF, ZERO_DIFF_* 1; KROK/LUGH: GF2020)
!     UW   shallow convection (JASON: legacy UW; KROK: new UW; LUGH: none, SHOC-MF replaces it)
!     CLD  microphysics (JASON: CLDMICR_OPTION BACM_1M; KROK/LUGH: GFDL_1M with a 10 hPa top limit; so L72 is always BACM_1M. onemsig_evap_mask defaults to 7)
!     MST  = GF + UW + CLD
!     BKG  background gravity wave drag (JASON: legacy GEOS source; KROK, LUGH: NCAR)
!     ORO  orographic gravity wave drag (JASON: legacy GEOS scheme; KROK, LUGH: NCAR)
!     GWD  = BKG + ORO
!     RAD  radiation (JASON: no precipitation in RRTMG; KROK/LUGH: RRTMGP, v1.8 data files)
!     CHM  prescribed chemistry (PChem H2O/OX DELP, PCRIT)
!     IAU  currently unused (mkiau decides on LM /= 72); the token is accepted but has no effect
!  A specific token wins over its group (MST, GWD).
!
!  SHOC-MF replaces UW shallow convection and Lock-Louis turbulence: it is on only if TRB and UW are both LUGH (or TURBULENCE_DO_SHOC is
!  set). If only one of them is LUGH, SHOC-MF is off and that one falls back to its KROK setting. PDFSHAPE is 6 with SHOC-MF and 1
!  otherwise, for the turbulence and every microphysics scheme.
!
!  An explicit key in AGCM.rc (or fvcore_layout.rc) always overrides what a component derives from these switches.
!  The old JASON_* keys no longer exist and KROK_CONFIG no longer takes ALL/AUTO/NONE: the program stops if one is found.

module GEOS_ConfigMod

  use ESMF
  use MAPL

  implicit none
  private

  public :: CFG_JASON, CFG_KROK, CFG_LUGH
  public :: config_of, jason_on, lugh_on, config_cldmicr, config_shoc, config_pdfshape, config_rrtmgp_dir, config_seq

  integer, parameter :: CFG_JASON = 1, CFG_KROK = 2, CFG_LUGH = 3

  interface config_of
     module procedure config_of_mapl, config_of_cf
  end interface
  interface jason_on
     module procedure jason_on_mapl, jason_on_cf
  end interface
  interface lugh_on
     module procedure lugh_on_mapl, lugh_on_cf
  end interface
  interface config_cldmicr
     module procedure config_cldmicr_mapl, config_cldmicr_cf
  end interface
  interface config_shoc
     module procedure config_shoc_mapl, config_shoc_cf
  end interface
  interface config_pdfshape
     module procedure config_pdfshape_mapl, config_pdfshape_cf
  end interface
  interface config_seq
     module procedure config_seq_mapl, config_seq_cf
  end interface

  integer, parameter :: NTOK = 13
  character(len=3), parameter :: KNOWN(NTOK) = [ 'DYN','SFC','TRB','GF ','UW ','CLD','MST','GWD','BKG','ORO','RAD','CHM','IAU' ]
  character(len=*), parameter :: UNSET = 'UNSET'
  character(len=8), parameter :: CFGNAME(3) = [ 'JASON   ','KROK    ','LUGH    ' ]

  type cfg_t
     character(len=ESMF_MAXSTR) :: model   = UNSET   ! MODEL_CONFIG
     character(len=ESMF_MAXSTR) :: lists(3) = UNSET  ! JASON_CONFIG, KROK_CONFIG, LUGH_CONFIG
     character(len=ESMF_MAXSTR) :: cldmicr = UNSET   ! CLDMICR_OPTION (explicit only)
     character(len=ESMF_MAXSTR) :: shoc    = UNSET   ! TURBULENCE_DO_SHOC (explicit only)
     character(len=ESMF_MAXSTR) :: pdf     = UNSET   ! PDFSHAPE (explicit only)
     integer :: lm = -1                              ! AGCM_LM
     real    :: seq = -999.                          ! SEQUENTIAL_PHYSICS (explicit only)
  end type cfg_t

  character(len=ESMF_MAXSTR), save :: announced(96) = ''
  integer, save :: nannounced = 0
  logical, save :: checked = .false.

  integer, parameter :: NOLD = 8
  character(len=14), parameter :: OLD_KEYS(NOLD) = [ 'JASON_UW      ','JASON_MFD_SC  ','JASON_PBL_SC  ','JASON_BELJAARS',  &
                                                     'JASON_LOUIS   ','JASON_LOCK    ','JASON_BKG     ','JASON_ORO     ' ]
  character(len=6),  parameter :: NEW_TOKEN(NOLD) = [ 'UW    ','UW    ','TRB   ','TRB   ','TRB   ','TRB   ','BKG   ','ORO   ' ]

contains

  subroutine announce(msg)
    character(len=*), intent(in) :: msg
    integer :: i
    logical :: found
    if (.not. MAPL_AM_I_ROOT()) return
    found = .false.
    do i = 1, nannounced
       if (trim(announced(i)) == trim(msg)) found = .true.
    end do
    if (.not. found .and. nannounced < size(announced)) then
       nannounced = nannounced + 1
       announced(nannounced) = msg
       print '(2A)', ' CONFIG: ', trim(msg)
    end if
  end subroutine announce

  subroutine die(msg)
    character(len=*), intent(in) :: msg
    if (MAPL_AM_I_ROOT()) print *, 'CONFIG: '//trim(msg)
    error stop 'CONFIG: invalid configuration'
  end subroutine die

  subroutine read_cfg_mapl(MAPL_state, c)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    type(cfg_t),         intent(out)   :: c
    character(len=ESMF_MAXSTR) :: tmp
    integer :: status, i
    call MAPL_GetResource(MAPL_state, c%model,    'MODEL_CONFIG:',       default=UNSET, RC=status)
    call MAPL_GetResource(MAPL_state, c%lists(1), 'JASON_CONFIG:',       default=UNSET, RC=status)
    call MAPL_GetResource(MAPL_state, c%lists(2), 'KROK_CONFIG:',        default=UNSET, RC=status)
    call MAPL_GetResource(MAPL_state, c%lists(3), 'LUGH_CONFIG:',        default=UNSET, RC=status)
    call MAPL_GetResource(MAPL_state, c%cldmicr,  'CLDMICR_OPTION:',     default=UNSET, RC=status)
    call MAPL_GetResource(MAPL_state, c%shoc,     'TURBULENCE_DO_SHOC:', default=UNSET, RC=status)
    call MAPL_GetResource(MAPL_state, c%pdf,      'PDFSHAPE:',           default=UNSET, RC=status)
    call MAPL_GetResource(MAPL_state, c%lm,       'AGCM_LM:',            default=-1,    RC=status)
    call MAPL_GetResource(MAPL_state, c%seq,      'SEQUENTIAL_PHYSICS:', default=-999., RC=status)
    if (.not. checked) then
       do i = 1, NOLD
          call MAPL_GetResource(MAPL_state, tmp, trim(OLD_KEYS(i))//':', default=UNSET, RC=status)
          if (trim(tmp) /= UNSET) call die('the key '//trim(OLD_KEYS(i))//' no longer exists; use the '//trim(NEW_TOKEN(i))// &
                                           ' token of JASON_CONFIG / KROK_CONFIG / LUGH_CONFIG or MODEL_CONFIG')
       end do
       call validate(c)
    end if
  end subroutine read_cfg_mapl

  subroutine read_cfg_cf(CF, c)
    type(ESMF_Config), intent(inout) :: CF
    type(cfg_t),       intent(out)   :: c
    character(len=ESMF_MAXSTR) :: tmp
    integer :: status, i
    call MAPL_GetResource(CF, c%model,    'MODEL_CONFIG:',       default=UNSET, RC=status)
    call MAPL_GetResource(CF, c%lists(1), 'JASON_CONFIG:',       default=UNSET, RC=status)
    call MAPL_GetResource(CF, c%lists(2), 'KROK_CONFIG:',        default=UNSET, RC=status)
    call MAPL_GetResource(CF, c%lists(3), 'LUGH_CONFIG:',        default=UNSET, RC=status)
    call MAPL_GetResource(CF, c%cldmicr,  'CLDMICR_OPTION:',     default=UNSET, RC=status)
    call MAPL_GetResource(CF, c%shoc,     'TURBULENCE_DO_SHOC:', default=UNSET, RC=status)
    call MAPL_GetResource(CF, c%pdf,      'PDFSHAPE:',           default=UNSET, RC=status)
    call MAPL_GetResource(CF, c%lm,       'AGCM_LM:',            default=-1,    RC=status)
    call MAPL_GetResource(CF, c%seq,      'SEQUENTIAL_PHYSICS:', default=-999., RC=status)
    if (.not. checked) then
       do i = 1, NOLD
          call MAPL_GetResource(CF, tmp, trim(OLD_KEYS(i))//':', default=UNSET, RC=status)
          if (trim(tmp) /= UNSET) call die('the key '//trim(OLD_KEYS(i))//' no longer exists; use the '//trim(NEW_TOKEN(i))// &
                                           ' token of JASON_CONFIG / KROK_CONFIG / LUGH_CONFIG or MODEL_CONFIG')
       end do
       call validate(c)
    end if
  end subroutine read_cfg_cf

  ! ---------------- pure functions of the resources already read ----------------

  function upper(s) result(u)
    character(len=*), intent(in) :: s
    character(len=ESMF_MAXSTR) :: u
    u = adjustl(ESMF_UtilStringUpperCase(trim(s)))
  end function upper

  ! the list as blank-separated, blank-delimited tokens
  function list_words(s) result(w)
    character(len=*), intent(in) :: s
    character(len=ESMF_MAXSTR+2) :: w
    integer :: i
    if (trim(s) == UNSET) then
       w = ' '
       return
    end if
    w = ' '//trim(upper(s))//' '
    do i = 1, len_trim(w)
       if (w(i:i) == '_' .or. w(i:i) == ',') w(i:i) = ' '
    end do
  end function list_words

  logical function in_list(c, k, tk)
    type(cfg_t),      intent(in) :: c
    integer,          intent(in) :: k
    character(len=*), intent(in) :: tk
    in_list = index(trim(list_words(c%lists(k)))//' ', ' '//trim(tk)//' ') > 0
  end function in_list

  function group_of(tk) result(g)
    character(len=*), intent(in) :: tk
    character(len=3) :: g
    select case (trim(tk))
    case ('GF','UW','CLD')
       g = 'MST'
    case ('BKG','ORO')
       g = 'GWD'
    case default
       g = tk
    end select
  end function group_of

  ! every token known, no token named twice, and no obsolete KROK_CONFIG value
  subroutine validate(c)
    type(cfg_t), intent(in) :: c
    character(len=ESMF_MAXSTR+2) :: w
    character(len=ESMF_MAXSTR) :: one
    integer :: k, i, j, n, pos, cnt
    logical :: ok
    character(len=ESMF_MAXSTR) :: m
    checked = .true.
    m = upper(c%model)
    if (trim(m) /= UNSET .and. trim(m) /= 'JASON' .and. trim(m) /= 'KROK' .and. trim(m) /= 'LUGH') &
       call die('MODEL_CONFIG: unknown value "'//trim(c%model)//'"; valid: JASON KROK LUGH')
    do k = 1, 3
       w = list_words(c%lists(k))
       n = len_trim(w)
       pos = 1
       do while (pos <= n)
          do while (pos <= n .and. w(pos:pos) == ' ')
             pos = pos + 1
          end do
          if (pos > n) exit
          j = pos
          do while (j <= n .and. w(j:j) /= ' ')
             j = j + 1
          end do
          one = w(pos:j-1)
          if (k == 2 .and. (trim(one) == 'ALL' .or. trim(one) == 'AUTO' .or. trim(one) == 'NONE')) &
             call die('KROK_CONFIG: "'//trim(one)//'" is obsolete; KROK_CONFIG lists the components that use the KROK settings. '// &
                      'Use MODEL_CONFIG: JASON | KROK | LUGH for all components')
          ok = .false.
          do i = 1, NTOK
             if (trim(one) == trim(KNOWN(i))) ok = .true.
          end do
          if (.not. ok) call die(trim(CFGNAME(k))//'_CONFIG: unknown component token "'//trim(one)// &
                                 '"; valid: DYN SFC TRB GF UW CLD MST GWD BKG ORO RAD CHM IAU')
          pos = j
       end do
    end do
    do i = 1, NTOK
       cnt = 0
       do k = 1, 3
          if (in_list(c, k, trim(KNOWN(i)))) cnt = cnt + 1
       end do
       if (cnt > 1) call die('component token '//trim(KNOWN(i))//' is named in more than one of JASON_CONFIG, KROK_CONFIG, LUGH_CONFIG')
    end do
  end subroutine validate

  ! configuration of one token before the SHOC-MF coupling
  integer function raw_level(c, token, lm_in)
    type(cfg_t),      intent(in) :: c
    character(len=*), intent(in) :: token
    integer, optional, intent(in) :: lm_in
    character(len=3) :: tk, grp
    character(len=ESMF_MAXSTR) :: m
    integer :: k, lm
    tk  = adjustl(upper(token))
    grp = group_of(tk)
    lm  = c%lm
    if (present(lm_in)) lm = lm_in
    m = upper(c%model)
    if (lm == 72) then
       raw_level = CFG_JASON
    else if (trim(m) == 'JASON') then
       raw_level = CFG_JASON
    else if (trim(m) == 'LUGH') then
       raw_level = CFG_LUGH
    else
       raw_level = CFG_KROK
    end if
    do k = 1, 3
       if (in_list(c, k, trim(grp))) raw_level = k
    end do
    do k = 1, 3
       if (in_list(c, k, trim(tk))) raw_level = k
    end do
    if (raw_level == CFG_LUGH .and. trim(tk) /= 'TRB' .and. trim(tk) /= 'UW') then
       raw_level = CFG_KROK
       call announce('LUGH for '//trim(tk)//' is the same as KROK (LUGH differs only in TRB, UW, SEQUENTIAL_PHYSICS): using KROK')
    end if
  end function raw_level

  integer function c_level(c, token, lm_in)
    type(cfg_t),      intent(in) :: c
    character(len=*), intent(in) :: token
    integer, optional, intent(in) :: lm_in
    character(len=3) :: tk
    character(len=ESMF_MAXSTR) :: msg
    integer :: lm
    logical :: trb_l, uw_l
    tk = adjustl(upper(token))
    c_level = raw_level(c, tk, lm_in)
    if (trim(tk) == 'TRB' .or. trim(tk) == 'UW') then
       trb_l = raw_level(c, 'TRB', lm_in) == CFG_LUGH
       uw_l  = raw_level(c, 'UW',  lm_in) == CFG_LUGH
       if ((trb_l .neqv. uw_l) .and. c_level == CFG_LUGH) then
          c_level = CFG_KROK
          call announce('TRB and UW are not both LUGH: SHOC-MF off, '//trim(tk)//' uses the KROK settings')
       end if
    end if
    lm = c%lm
    if (present(lm_in)) lm = lm_in
    write(msg, '(A,I0,2A)') 'LM=', lm, '  '//trim(tk)//'=', trim(CFGNAME(c_level))
    msg = 'MODEL_CONFIG='//trim(merge_model(c))//' '//trim(msg)
    call announce(msg)
  end function c_level

  function merge_model(c) result(m)
    type(cfg_t), intent(in) :: c
    character(len=ESMF_MAXSTR) :: m
    if (trim(c%model) == UNSET) then
       m = 'KROK'
    else
       m = upper(c%model)
    end if
  end function merge_model

  logical function c_shoc(c)
    type(cfg_t), intent(in) :: c
    integer :: v, ios
    if (trim(c%shoc) /= UNSET) then
       read(c%shoc, *, iostat=ios) v
       if (ios /= 0) call die('TURBULENCE_DO_SHOC: not an integer: "'//trim(c%shoc)//'"')
       c_shoc = v /= 0
    else
       c_shoc = raw_level(c, 'TRB') == CFG_LUGH .and. raw_level(c, 'UW') == CFG_LUGH
    end if
    call announce('SHOC-MF='//merge('on ', 'off', c_shoc))
  end function c_shoc

  real function c_seq(c)
    type(cfg_t), intent(in) :: c
    character(len=ESMF_MAXSTR) :: msg
    logical :: lugh_shoc
    lugh_shoc = raw_level(c, 'TRB') == CFG_LUGH .and. c_shoc(c)
    if (c%seq > -900.) then
       c_seq = c%seq
       if (c_seq > 0. .and. .not. lugh_shoc) then
          write(msg, '(A,F0.1,A)') 'WARNING: SEQUENTIAL_PHYSICS=', c_seq, ' outside LUGH is not yet verified'
          call announce(msg)
       end if
    else if (lugh_shoc) then
       c_seq = 2.0
    else
       c_seq = 0.0
    end if
  end function c_seq

  function c_cldmicr(c) result(opt)
    type(cfg_t), intent(in) :: c
    character(len=ESMF_MAXSTR) :: opt
    if (trim(c%cldmicr) /= UNSET) then
       opt = adjustl(c%cldmicr)
    else if (raw_level(c, 'CLD') /= CFG_JASON) then
       opt = 'GFDL_1M'
    else
       opt = 'BACM_1M'
    end if
    call announce('CLDMICR_OPTION='//trim(opt))
  end function c_cldmicr

  real function c_pdfshape(c)
    type(cfg_t), intent(in) :: c
    integer :: ios
    if (trim(c%pdf) /= UNSET) then
       read(c%pdf, *, iostat=ios) c_pdfshape
       if (ios /= 0) call die('PDFSHAPE: not a number: "'//trim(c%pdf)//'"')
    else if (c_shoc(c)) then
       c_pdfshape = 6.0
    else
       c_pdfshape = 1.0
    end if
    call announce('PDFSHAPE='//merge('6', '1', c_pdfshape > 5.5 .and. c_pdfshape < 6.5)//'  (all microphysics and turbulence)')
  end function c_pdfshape

  ! ---------------- public wrappers: MAPL_MetaComp (Initialize, Run) ----------------

  integer function config_of_mapl(MAPL_state, token, lm)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    character(len=*),    intent(in)    :: token
    integer, optional,   intent(in)    :: lm
    type(cfg_t) :: c
    call read_cfg_mapl(MAPL_state, c)
    config_of_mapl = c_level(c, token, lm)
  end function config_of_mapl

  logical function jason_on_mapl(MAPL_state, token, lm)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    character(len=*),    intent(in)    :: token
    integer, optional,   intent(in)    :: lm
    jason_on_mapl = config_of_mapl(MAPL_state, token, lm) == CFG_JASON
  end function jason_on_mapl

  logical function lugh_on_mapl(MAPL_state, token, lm)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    character(len=*),    intent(in)    :: token
    integer, optional,   intent(in)    :: lm
    lugh_on_mapl = config_of_mapl(MAPL_state, token, lm) == CFG_LUGH
  end function lugh_on_mapl

  logical function config_shoc_mapl(MAPL_state)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    type(cfg_t) :: c
    call read_cfg_mapl(MAPL_state, c)
    config_shoc_mapl = c_shoc(c)
  end function config_shoc_mapl

  real function config_seq_mapl(MAPL_state)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    type(cfg_t) :: c
    call read_cfg_mapl(MAPL_state, c)
    config_seq_mapl = c_seq(c)
  end function config_seq_mapl

  function config_cldmicr_mapl(MAPL_state) result(opt)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    character(len=ESMF_MAXSTR) :: opt
    type(cfg_t) :: c
    call read_cfg_mapl(MAPL_state, c)
    opt = c_cldmicr(c)
  end function config_cldmicr_mapl

  real function config_pdfshape_mapl(MAPL_state)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    type(cfg_t) :: c
    call read_cfg_mapl(MAPL_state, c)
    config_pdfshape_mapl = c_pdfshape(c)
  end function config_pdfshape_mapl

  ! Directory prefix of the RRTMGP data files: with RRTMGP (RAD not JASON) the v1.8 files of the ExtData tree, otherwise empty (bare file names)
  function config_rrtmgp_dir(MAPL_state) result(dir)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    character(len=40) :: dir
    if (.not. jason_on_mapl(MAPL_state, 'RAD')) then
       dir = 'ExtData/g5gcm/radiation/RRTMGP/v1.8/'
    else
       dir = ' '
    end if
  end function config_rrtmgp_dir

  ! ---------------- public wrappers: ESMF_Config (SetServices) ----------------

  integer function config_of_cf(CF, token, lm)
    type(ESMF_Config), intent(inout) :: CF
    character(len=*),  intent(in)    :: token
    integer, optional, intent(in)    :: lm
    type(cfg_t) :: c
    call read_cfg_cf(CF, c)
    config_of_cf = c_level(c, token, lm)
  end function config_of_cf

  logical function jason_on_cf(CF, token, lm)
    type(ESMF_Config), intent(inout) :: CF
    character(len=*),  intent(in)    :: token
    integer, optional, intent(in)    :: lm
    jason_on_cf = config_of_cf(CF, token, lm) == CFG_JASON
  end function jason_on_cf

  logical function lugh_on_cf(CF, token, lm)
    type(ESMF_Config), intent(inout) :: CF
    character(len=*),  intent(in)    :: token
    integer, optional, intent(in)    :: lm
    lugh_on_cf = config_of_cf(CF, token, lm) == CFG_LUGH
  end function lugh_on_cf

  logical function config_shoc_cf(CF)
    type(ESMF_Config), intent(inout) :: CF
    type(cfg_t) :: c
    call read_cfg_cf(CF, c)
    config_shoc_cf = c_shoc(c)
  end function config_shoc_cf

  real function config_seq_cf(CF)
    type(ESMF_Config), intent(inout) :: CF
    type(cfg_t) :: c
    call read_cfg_cf(CF, c)
    config_seq_cf = c_seq(c)
  end function config_seq_cf

  function config_cldmicr_cf(CF) result(opt)
    type(ESMF_Config), intent(inout) :: CF
    character(len=ESMF_MAXSTR) :: opt
    type(cfg_t) :: c
    call read_cfg_cf(CF, c)
    opt = c_cldmicr(c)
  end function config_cldmicr_cf

  real function config_pdfshape_cf(CF)
    type(ESMF_Config), intent(inout) :: CF
    type(cfg_t) :: c
    call read_cfg_cf(CF, c)
    config_pdfshape_cf = c_pdfshape(c)
  end function config_pdfshape_cf

end module GEOS_ConfigMod
