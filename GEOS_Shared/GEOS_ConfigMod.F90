!  GEOS_ConfigMod -- model configuration switches shared by the GEOSgcm_GridComp components.
!
!  Configurations:
!     JASON  legacy (v11, L72) settings
!     KROK   newer per-component options at LM /= 72 (default MODEL_CONFIG). At L72 the base is JASON.
!     LUGH   KROK plus SHOC-MF turbulence, no UW, SEQUENTIAL_PHYSICS 2, and LUGH token reporting (including CLD).
!
!  AGCM.rc:
!     MODEL_CONFIG: JASON | KROK | LUGH     base configuration (default KROK). At L72 the base is JASON.
!     JASON_CONFIG: ...                     tokens forced to JASON ('_' or ',' separated)
!     KROK_CONFIG:  ...                     tokens forced to KROK
!     LUGH_CONFIG:  ...                     tokens forced to LUGH
!
!  Tokens:
!     DYN, SFC, TRB, GF, UW, CLD, MST (=GF+UW+CLD), GWD (=BKG+ORO), BKG, ORO, RAD, CHM, IAU
!
!  SHOC-MF coupling:
!     SHOC-MF is on by default when both TRB and UW resolve to LUGH (unless overridden by TURBULENCE_DO_SHOC).
!     If only one of TRB or UW is LUGH, c_level logs a notice and falls that token back to KROK for coupling clarity.
!
!  HGT_SURFACE defaults (config_hgt_surface):
!     LM == 72 -> 0.0
!     LUGH (any LM, unless overridden to JASON/KROK via SFC) -> 0.0
!     KROK with LM /= 72 -> 50.0

module GEOS_ConfigMod

  use ESMF
  use MAPL

  implicit none
  private

  public :: CFG_JASON, CFG_KROK, CFG_LUGH
  public :: config_of, jason_on, krok_on, lugh_on
  public :: config_cldmicr, config_shoc, config_pdfshape, config_rrtmgp_dir, config_seq
  public :: config_hgt_surface
  public :: sh_sigma, md_sigma, dp_sigma, gw_sigma

  integer, parameter :: CFG_JASON = 1, CFG_KROK = 2, CFG_LUGH = 3

  interface config_of;          module procedure config_of_mapl,          config_of_cf;          end interface
  interface jason_on;           module procedure jason_on_mapl,           jason_on_cf;           end interface
  interface krok_on;            module procedure krok_on_mapl,            krok_on_cf;            end interface
  interface lugh_on;            module procedure lugh_on_mapl,            lugh_on_cf;            end interface
  interface config_cldmicr;     module procedure config_cldmicr_mapl,     config_cldmicr_cf;     end interface
  interface config_shoc;        module procedure config_shoc_mapl,        config_shoc_cf;        end interface
  interface config_pdfshape;    module procedure config_pdfshape_mapl,    config_pdfshape_cf;    end interface
  interface config_seq;         module procedure config_seq_mapl,         config_seq_cf;         end interface
  interface config_hgt_surface; module procedure config_hgt_surface_mapl, config_hgt_surface_cf; end interface

  integer, parameter :: NTOK = 13
  character(len=3), parameter :: KNOWN(NTOK) = [ &
       'DYN','SFC','TRB','GF ','UW ','CLD','MST','GWD','BKG','ORO','RAD','CHM','IAU' ]
  character(len=*), parameter :: UNSET = 'UNSET'
  character(len=8), parameter :: CFGNAME(3) = [ 'JASON   ','KROK    ','LUGH    ' ]

  type cfg_t
     character(len=ESMF_MAXSTR) :: model    = UNSET
     character(len=ESMF_MAXSTR) :: lists(3) = UNSET
     character(len=ESMF_MAXSTR) :: cldmicr  = UNSET
     character(len=ESMF_MAXSTR) :: shoc     = UNSET
     character(len=ESMF_MAXSTR) :: pdf      = UNSET
     integer                    :: lm       = -1
     real                       :: seq      = -999.
  end type cfg_t

  character(len=ESMF_MAXSTR), save :: announced(96) = ''
  integer, save :: nannounced = 0
  logical, save :: checked = .false.

  integer, parameter :: NOLD = 8
  character(len=14), parameter :: OLD_KEYS(NOLD) = [ &
       'JASON_UW      ','JASON_MFD_SC  ','JASON_PBL_SC  ','JASON_BELJAARS', &
       'JASON_LOUIS   ','JASON_LOCK    ','JASON_BKG     ','JASON_ORO     ' ]
  character(len=6),  parameter :: NEW_TOKEN(NOLD) = [ &
       'UW    ','UW    ','TRB   ','TRB   ','TRB   ','TRB   ','BKG   ','ORO   ' ]

  ! ---------------------------------------------------------------------------
  ! Scale-aware parameters (all lengths in meters), initialized to baseline
  ! defaults and updated once when populate_cfg runs.
  ! ---------------------------------------------------------------------------
  real, parameter :: SH_SIGMA_DX_DEF =  750.0, SH_SIGMA_EXP_DEF = 2.0
  real, parameter :: MD_SIGMA_DX_DEF =  750.0, MD_SIGMA_EXP_DEF = 2.0
  real, parameter :: DP_SIGMA_DX_DEF =  750.0, DP_SIGMA_EXP_DEF = 2.0
  real, parameter :: GW_SIGMA_DX_DEF = 1000.0, GW_SIGMA_EXP_DEF = 1.0

  real, save :: sh_dx_cfg  = SH_SIGMA_DX_DEF, sh_exp_cfg  = SH_SIGMA_EXP_DEF
  real, save :: md_dx_cfg  = MD_SIGMA_DX_DEF, md_exp_cfg  = MD_SIGMA_EXP_DEF
  real, save :: dp_dx_cfg  = DP_SIGMA_DX_DEF, dp_exp_cfg  = DP_SIGMA_EXP_DEF
  real, save :: gw_dx_cfg  = GW_SIGMA_DX_DEF, gw_exp_cfg  = GW_SIGMA_EXP_DEF

contains

  subroutine announce(msg)
    character(len=*), intent(in) :: msg
    integer :: i
    if (.not. MAPL_AM_I_ROOT()) return
    do i = 1, nannounced
       if (trim(announced(i)) == trim(msg)) return
    end do
    if (nannounced < size(announced)) then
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

  subroutine populate_cfg(c, read_str, read_int, read_real)
    type(cfg_t), intent(out) :: c
    interface
       subroutine read_str(key, val)
         character(len=*), intent(in)  :: key
         character(len=*), intent(out) :: val
       end subroutine read_str
       subroutine read_int(key, val)
         character(len=*), intent(in)  :: key
         integer,          intent(out) :: val
       end subroutine read_int
       subroutine read_real(key, val)
         character(len=*), intent(in)  :: key
         real,             intent(out) :: val
       end subroutine read_real
    end interface
    character(len=ESMF_MAXSTR) :: tmp
    integer :: i

    call read_str('MODEL_CONFIG:',        c%model)
    call read_str('JASON_CONFIG:',        c%lists(1))
    call read_str('KROK_CONFIG:',         c%lists(2))
    call read_str('LUGH_CONFIG:',         c%lists(3))
    call read_str('CLDMICR_OPTION:',      c%cldmicr)
    call read_str('TURBULENCE_DO_SHOC:',  c%shoc)
    call read_str('PDFSHAPE:',            c%pdf)
    call read_int('AGCM_LM:',             c%lm)
    call read_real('SEQUENTIAL_PHYSICS:', c%seq)

    if (.not. checked) then
       call read_real_opt('SH_SIGMA_DX:',  sh_dx_cfg,  SH_SIGMA_DX_DEF)
       call read_real_opt('SH_SIGMA_EXP:', sh_exp_cfg, SH_SIGMA_EXP_DEF)
       call read_real_opt('MD_SIGMA_DX:',  md_dx_cfg,  MD_SIGMA_DX_DEF)
       call read_real_opt('MD_SIGMA_EXP:', md_exp_cfg, MD_SIGMA_EXP_DEF)
       call read_real_opt('DP_SIGMA_DX:',  dp_dx_cfg,  DP_SIGMA_DX_DEF)
       call read_real_opt('DP_SIGMA_EXP:', dp_exp_cfg, DP_SIGMA_EXP_DEF)
       call read_real_opt('GW_SIGMA_DX:',  gw_dx_cfg,  GW_SIGMA_DX_DEF)
       call read_real_opt('GW_SIGMA_EXP:', gw_exp_cfg, GW_SIGMA_EXP_DEF)
        if (any([sh_dx_cfg, md_dx_cfg, dp_dx_cfg, gw_dx_cfg] <= 0.0)) then
           call die('*_SIGMA_DX values must be strictly positive (> 0.0)')
        end if

       do i = 1, NOLD
          call read_str(trim(OLD_KEYS(i))//':', tmp)
          if (trim(tmp) /= UNSET) then
             call die('the key '//trim(OLD_KEYS(i))//' no longer exists; use the '//trim(NEW_TOKEN(i))// &
                      ' token of JASON_CONFIG / KROK_CONFIG / LUGH_CONFIG or MODEL_CONFIG')
          end if
       end do
       call validate(c)
    end if

  contains

    subroutine read_real_opt(key, val, default_val)
      character(len=*), intent(in)  :: key
      real,             intent(out) :: val
      real,             intent(in)  :: default_val
      character(len=ESMF_MAXSTR) :: msg
      character(len=32) :: kname
      real :: rtmp
      integer :: n

      call read_real(key, rtmp)
      kname = adjustl(key)
      n = len_trim(kname)
      if (n > 0 .and. kname(n:n) == ':') kname(n:n) = ' '

      if (rtmp > -900.) then
         val = rtmp
         write(msg, '(A,G0,A,G0,A)') trim(kname)//'=', val, '  (AGCM.rc override; default=', default_val, ')'
      else
         val = default_val
         write(msg, '(A,G0,A)') trim(kname)//'=', val, '  (default)'
      end if
      call announce(trim(msg))
    end subroutine read_real_opt

  end subroutine populate_cfg

  subroutine read_cfg_mapl(MAPL_state, c)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    type(cfg_t),         intent(out)   :: c
    call populate_cfg(c, get_s, get_i, get_r)
  contains
    subroutine get_s(key, val)
      character(len=*), intent(in)  :: key
      character(len=*), intent(out) :: val
      integer :: status
      call MAPL_GetResource(MAPL_state, val, key, default=UNSET, RC=status)
    end subroutine get_s
    subroutine get_i(key, val)
      character(len=*), intent(in)  :: key
      integer,          intent(out) :: val
      integer :: status
      call MAPL_GetResource(MAPL_state, val, key, default=-1, RC=status)
    end subroutine get_i
    subroutine get_r(key, val)
      character(len=*), intent(in)  :: key
      real,             intent(out) :: val
      integer :: status
      call MAPL_GetResource(MAPL_state, val, key, default=-999., RC=status)
    end subroutine get_r
  end subroutine read_cfg_mapl

  subroutine read_cfg_cf(CF, c)
    type(ESMF_Config), intent(inout) :: CF
    type(cfg_t),       intent(out)   :: c
    call populate_cfg(c, get_s, get_i, get_r)
  contains
    subroutine get_s(key, val)
      character(len=*), intent(in)  :: key
      character(len=*), intent(out) :: val
      integer :: status
      call MAPL_GetResource(CF, val, key, default=UNSET, RC=status)
    end subroutine get_s
    subroutine get_i(key, val)
      character(len=*), intent(in)  :: key
      integer,          intent(out) :: val
      integer :: status
      call MAPL_GetResource(CF, val, key, default=-1, RC=status)
    end subroutine get_i
    subroutine get_r(key, val)
      character(len=*), intent(in)  :: key
      real,             intent(out) :: val
      integer :: status
      call MAPL_GetResource(CF, val, key, default=-999., RC=status)
    end subroutine get_r
  end subroutine read_cfg_cf

  ! ---------------- pure functions of the resources already read ----------------

  function upper(s) result(u)
    character(len=*), intent(in) :: s
    character(len=ESMF_MAXSTR) :: u
    u = adjustl(ESMF_UtilStringUpperCase(trim(s)))
  end function upper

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
    in_list = index(trim(list_words(c%lists(k)))//' ', ' '//trim(upper(tk))//' ') > 0
  end function in_list

  function group_of(tk) result(g)
    character(len=*), intent(in) :: tk
    character(len=3) :: g
    select case (trim(tk))
    case ('GF','UW','CLD'); g = 'MST'
    case ('BKG','ORO');     g = 'GWD'
    case default;          g = tk
    end select
  end function group_of

  function merge_model(c) result(m)
    type(cfg_t), intent(in) :: c
    character(len=ESMF_MAXSTR) :: m
    if (trim(c%model) == UNSET) then
       m = 'KROK'
    else
       m = upper(c%model)
    end if
  end function merge_model

  subroutine validate(c)
    type(cfg_t), intent(in) :: c
    character(len=ESMF_MAXSTR+2) :: w
    character(len=ESMF_MAXSTR) :: one, m
    integer :: k, i, j, n, pos, cnt
    logical :: ok

    checked = .true.
    m = upper(c%model)
    if (trim(m) /= UNSET .and. trim(m) /= 'JASON' .and. trim(m) /= 'KROK' .and. trim(m) /= 'LUGH') then
       call die('MODEL_CONFIG: unknown value "'//trim(c%model)//'"; valid: JASON KROK LUGH')
    end if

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
          if (k == 2 .and. (trim(one) == 'ALL' .or. trim(one) == 'AUTO' .or. trim(one) == 'NONE')) then
             call die('KROK_CONFIG: "'//trim(one)//'" is obsolete; use MODEL_CONFIG: JASON | KROK | LUGH')
          end if
          ok = any(KNOWN == trim(one))
          if (.not. ok) then
             call die(trim(CFGNAME(k))//'_CONFIG: unknown component token "'//trim(one)// &
                      '"; valid: DYN SFC TRB GF UW CLD MST GWD BKG ORO RAD CHM IAU')
          end if
          pos = j
       end do
    end do

    do i = 1, NTOK
       cnt = count([ in_list(c, 1, KNOWN(i)), in_list(c, 2, KNOWN(i)), in_list(c, 3, KNOWN(i)) ])
       if (cnt > 1) then
          call die('component token '//trim(KNOWN(i))//' is named in more than one *_CONFIG list')
       end if
    end do
  end subroutine validate

  integer function raw_level(c, token, lm_in)
    type(cfg_t),       intent(in) :: c
    character(len=*),  intent(in) :: token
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
       if (in_list(c, k, grp)) raw_level = k
    end do
    do k = 1, 3
       if (in_list(c, k, tk))  raw_level = k
    end do
  end function raw_level

  integer function c_level(c, token, lm_in)
    type(cfg_t),       intent(in) :: c
    character(len=*),  intent(in) :: token
    integer, optional, intent(in) :: lm_in
    character(len=3) :: tk
    character(len=ESMF_MAXSTR) :: msg, lm_str
    integer :: lm
    logical :: trb_l, uw_l

    tk = adjustl(upper(token))
    c_level = raw_level(c, tk, lm_in)

    if (tk == 'TRB' .or. tk == 'UW') then
       trb_l = raw_level(c, 'TRB', lm_in) == CFG_LUGH
       uw_l  = raw_level(c, 'UW',  lm_in) == CFG_LUGH
       if ((trb_l .neqv. uw_l) .and. c_level == CFG_LUGH) then
          c_level = CFG_KROK
          call announce('TRB and UW are not both LUGH: SHOC-MF off, '//tk//' uses KROK for coupling')
       end if
    end if

    lm = c%lm
    if (present(lm_in)) lm = lm_in
    if (lm > 0) then
       write(lm_str, '(A,I0)') ' LM=', lm
    else
       lm_str = ''
    end if
    write(msg, '(4A)') 'MODEL_CONFIG=', trim(merge_model(c)), trim(lm_str), '  '//tk//'='//trim(CFGNAME(c_level))
    call announce(trim(msg))
  end function c_level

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

  real function c_seq(c) result(res)
    type(cfg_t), intent(in) :: c
    character(len=ESMF_MAXSTR) :: msg
    logical :: lugh_shoc

    lugh_shoc = (raw_level(c, 'TRB') == CFG_LUGH) .and. c_shoc(c)

    if (c%seq > -900.) then
       res = c%seq
       if (res > 0. .and. .not. lugh_shoc) then
          write(msg, '(A,F0.1,A)') 'WARNING: SEQUENTIAL_PHYSICS=', res, ' outside LUGH is not yet verified'
          call announce(trim(msg))
       end if
    else if (lugh_shoc) then
       res = 2.0
    else
       res = 0.0
    end if

    write(msg, '(A,F0.1)') 'SEQUENTIAL_PHYSICS=', res
    call announce(trim(msg))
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

  real function c_hgt_surface(c, lm_in) result(hgt)
    type(cfg_t),       intent(in) :: c
    integer, optional, intent(in) :: lm_in
    character(len=ESMF_MAXSTR) :: msg
    integer :: lm, lvl

    lm = c%lm
    if (present(lm_in)) lm = lm_in

    if (lm == 72) then
       hgt = 0.0
    else if (in_list(c, 1, 'SFC')) then
       hgt = 0.0
    else if (in_list(c, 3, 'SFC')) then
       hgt = 0.0
    else if (in_list(c, 2, 'SFC')) then
       hgt = 50.0
    else if (trim(upper(c%model)) == 'LUGH') then
       hgt = 0.0
    else
       lvl = raw_level(c, 'SFC', lm_in)
       if (lvl == CFG_JASON) then
          hgt = 0.0
       else
          hgt = 50.0
       end if
    end if

    write(msg, '(A,F5.1,A,I0)') 'HGT_SURFACE=', hgt, '  LM=', lm
    call announce(trim(msg))
  end function c_hgt_surface

  ! ---------------- public wrappers: MAPL_MetaComp ----------------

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

  logical function krok_on_mapl(MAPL_state, token, lm)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    character(len=*),    intent(in)    :: token
    integer, optional,   intent(in)    :: lm
    krok_on_mapl = config_of_mapl(MAPL_state, token, lm) == CFG_KROK
  end function krok_on_mapl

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

  real function config_hgt_surface_mapl(MAPL_state, lm)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    integer, optional,   intent(in)    :: lm
    type(cfg_t) :: c
    call read_cfg_mapl(MAPL_state, c)
    config_hgt_surface_mapl = c_hgt_surface(c, lm)
  end function config_hgt_surface_mapl

  function config_rrtmgp_dir(MAPL_state) result(dir)
    type(MAPL_MetaComp), intent(inout) :: MAPL_state
    character(len=40) :: dir
    if (.not. jason_on_mapl(MAPL_state, 'RAD')) then
       dir = 'ExtData/g5gcm/radiation/RRTMGP/v1.8/'
    else
       dir = ' '
    end if
  end function config_rrtmgp_dir

  ! ---------------- public wrappers: ESMF_Config ----------------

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

  logical function krok_on_cf(CF, token, lm)
    type(ESMF_Config), intent(inout) :: CF
    character(len=*),  intent(in)    :: token
    integer, optional, intent(in)    :: lm
    krok_on_cf = config_of_cf(CF, token, lm) == CFG_KROK
  end function krok_on_cf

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

  real function config_hgt_surface_cf(CF, lm)
    type(ESMF_Config), intent(inout) :: CF
    integer, optional, intent(in)    :: lm
    type(cfg_t) :: c
    call read_cfg_cf(CF, c)
    config_hgt_surface_cf = c_hgt_surface(c, lm)
  end function config_hgt_surface_cf

  ! ---------------- pure sigma parameterizations ----------------

  pure elemental real function arakawa_sigma_core(dx, base_dx, base_exp) result(res)
    real, intent(in) :: dx, base_dx, base_exp
    real, parameter  :: A_COEFF = 0.9839
    real, parameter  :: K_COEFF = 0.09835

    res = (1.0 - A_COEFF * exp(-K_COEFF * (dx / base_dx))) ** base_exp
  end function arakawa_sigma_core

  pure elemental real function sh_sigma(dx, BASE_DX, BASE_EXP) result(res)
    real,           intent(in) :: dx
    real, optional, intent(in) :: BASE_DX, BASE_EXP
    real :: base_len, tmp_exp

    base_len = sh_dx_cfg;  if (present(BASE_DX))  base_len = BASE_DX
    tmp_exp  = sh_exp_cfg; if (present(BASE_EXP)) tmp_exp  = BASE_EXP
    res = arakawa_sigma_core(dx, base_len, tmp_exp)
  end function sh_sigma

  pure elemental real function md_sigma(dx, BASE_DX, BASE_EXP) result(res)
    real,           intent(in) :: dx
    real, optional, intent(in) :: BASE_DX, BASE_EXP
    real :: base_len, tmp_exp

    base_len = md_dx_cfg;  if (present(BASE_DX))  base_len = BASE_DX
    tmp_exp  = md_exp_cfg; if (present(BASE_EXP)) tmp_exp  = BASE_EXP
    res = arakawa_sigma_core(dx, base_len, tmp_exp)
  end function md_sigma

  pure elemental real function dp_sigma(dx, BASE_DX, BASE_EXP) result(res)
    real,           intent(in) :: dx
    real, optional, intent(in) :: BASE_DX, BASE_EXP
    real :: base_len, tmp_exp

    base_len = dp_dx_cfg;  if (present(BASE_DX))  base_len = BASE_DX
    tmp_exp  = dp_exp_cfg; if (present(BASE_EXP)) tmp_exp  = BASE_EXP
    res = arakawa_sigma_core(dx, base_len, tmp_exp)
  end function dp_sigma

  pure elemental real function gw_sigma(imsize, BASE_DX, BASE_EXP) result(res)
    integer,        intent(in) :: imsize
    real, optional, intent(in) :: BASE_DX, BASE_EXP
    real :: dx_m, base_len, tmp_exp

    dx_m     = 3.6e7 / real(imsize)
    base_len = gw_dx_cfg;  if (present(BASE_DX))  base_len = BASE_DX
    tmp_exp  = gw_exp_cfg; if (present(BASE_EXP)) tmp_exp  = BASE_EXP
    res = arakawa_sigma_core(dx_m, base_len, tmp_exp)
  end function gw_sigma

end module GEOS_ConfigMod

