function input_closedcavity(outdir)
% 3D-GAPS input generator: closed-cavity mass-conservation benchmark (T3).
%
% Based on input_gapFW17_panels.m and input_FW17.pf (same layout as input_flatplate.m of T1).
% The whole .pf is written by this file; no template txt files are read.
%
%     input_closedcavity            % writes into the current folder
%     input_closedcavity('cases')   % writes into the folder 'cases' (created if missing)
%
% Output:  input_cav_<case>.pf for every case in define_cases(), and cases.csv
%
% Geometry (mm): a box  x = -halfx..halfx,  y = -halfy..halfy,  z = 0..H.
%   BottomW, BottomCu, BottomFe   three coplanar strips at z = 0 (equal width, normal +z)
%   SideXm, SideXp, SideYm, SideYp   four side walls (S.side_mat), normal into the box
%   INJ                            the lid at z = H, normal -z. It carries the D source
%                                  (BG.surface = INJ) and its TYPE is the case parameter:
%       ST_LossRegion  open lid; particles reaching it leave (negative control)
%       ST_Reflection  closes the box if the surface reflects every particle [Unverified]
%       ST_Normal      closes the box as an ordinary wall (material S.lid_mat)
%       ST_Sticking    closes the box if the surface absorbs every particle  [Unverified]
%       ST_Transparent INJ becomes a transparent plane S.delta below a real wall lid 'Lid'
%                      (ST_Normal); the box is closed whatever INJ does to particles [Unverified:
%                      whether a D source works on a transparent surface]
%   There are no periodic planes: every surface is a real wall.
%
% Purpose: see METHOD.md. In a closed box no atom can leave, so for every metal the net rates
% of all surfaces must add up to zero and every D atom must end up trapped in a wall.
%
% Abbreviations: INJ injection plane (here: the lid), ST surface type, EM_CTE constant energy,
% AM_CTE constant angle, AM_COS cosine angular distribution, RM_FIT constant/fitted reflection
% coefficient, RM_ERO reflection coefficient from ERO data, PPS / PPC test particles per step /
% per wall cell.

if nargin < 1, outdir = pwd; end
if ~exist(outdir, 'dir'), mkdir(outdir); end

%% ---- settings -----------------------------------------------------------------------
S.Dflux      = 8.7607e+15;          % cm^-2 s^-1 (FWP17 value of FW17)
S.halfx      = 50;                  % mm
S.halfy      = 50;                  % mm
S.H          = 100;                 % mm, default box height (cube with a = b = 100 mm)
S.delta      = 1;                   % mm, depth of the transparent INJ plane below the lid (ST_Transparent case)
S.cellsize   = 5;                   % mm; coarse cells are enough because only totals are tested
S.strips     = {'w', 'cu', 'fe'};   % bottom materials, equal widths along x
S.side_mat   = 'fe';                % material of the four side walls
S.lid_mat    = 'fe';                % material of the lid when it is a wall (ST_Normal)
S.PPS        = 100000;              % D test particles per step (as in FW17)
S.PPC        = 100;                 % sputtered test particles per cell (FW17: 500)
S.nsteps     = 20;
S.dt         = 1.0;
S.ang_normal = 0;                   % mDbgn.Ainj_value (deg) meaning NORMAL incidence under AM_CTE;
                                    % same meaning as in input_flatplate.m (decide with T1 cases P0/P90)
S.lid_closed = 'ST_Reflection';     % lid type used by the generic cases K_cos and K_cos_ero;
                                    % set it to a type that passed the closure probe (K_refl, K_norm, K_stick)
S.ero_A00    = 0.5;                 % [_d] A[0][0] used as fallback under RM_ERO (FW17 value)

cases = define_cases(S);
ncase = numel(cases);

fcsv = fopen(fullfile(outdir, 'cases.csv'), 'w');
fprintf(fcsv, 'name,TaskName,lid,angmodel,ang_deg,E_eV,rmodel,A00,Dflux,nsteps,seed,a_mm,b_mm,h_mm,dt,strips,normal,desc\n');
for i = 1:ncase
    c = cases{i};
    write_pf(fullfile(outdir, ['input_cav_' c.name '.pf']), c, S);
    fprintf(fcsv, '%s,ITER_cav_%s,%s,%s,%g,%g,%s,%.4f,%.4e,%i,%i,%g,%g,%g,%g,%s,%i,"%s"\n', ...
        c.name, c.name, c.lid, c.angmodel, c.ang, c.E, c.rmodel, c.A00, c.Dflux, S.nsteps, c.seed, ...
        2*S.halfx, 2*S.halfy, c.H, S.dt, strjoin(S.strips, '+'), c.normal, c.desc);
    fprintf('written input_cav_%s.pf   %s\n', c.name, c.desc);
end
fclose(fcsv);
area_cm2 = (2*S.halfx) * (2*S.halfy) / 100;
fprintf('written cases.csv (%i cases)\n', ncase);
fprintf('lid area = %.4f cm^2, D injected per step = Dflux*area*dt = %.4e atoms\n', area_cm2, S.Dflux*area_cm2*S.dt);
end


%% ---- case list ----------------------------------------------------------------------
function cases = define_cases(S)
    a = S.ang_normal;  F = S.Dflux;  H = S.H;  L = S.lid_closed;
    cases = {};
    %           name         lid              angle model  angle E     rmodel   A00  Dflux  seed H     normal  description
    cases{end+1} = mk('K_refl',      'ST_Reflection', 'AM_CTE', a, 1000, 'RM_FIT', 0.0, F, 0, H,     1, 'closure probe: reflecting lid, normal D, no reflection');
    cases{end+1} = mk('K_norm',      'ST_Normal',     'AM_CTE', a, 1000, 'RM_FIT', 0.0, F, 0, H,     1, 'closure probe: lid as ordinary wall');
    cases{end+1} = mk('K_stick',     'ST_Sticking',   'AM_CTE', a, 1000, 'RM_FIT', 0.0, F, 0, H,     1, 'closure probe: sticking lid');
    cases{end+1} = mk('K_transp',    'ST_Transparent','AM_CTE', a, 1000, 'RM_FIT', 0.0, F, 0, H,     1, 'closure probe: transparent INJ below a wall lid');
    cases{end+1} = mk('K_open',      'ST_LossRegion', 'AM_CTE', a, 1000, 'RM_FIT', 0.0, F, 0, H,     1, 'negative control: open lid, escape = view factor');
    cases{end+1} = mk('K_open_h50',  'ST_LossRegion', 'AM_CTE', a, 1000, 'RM_FIT', 0.0, F, 0, 50,    1, 'open lid, H = 50 mm');
    cases{end+1} = mk('K_open_h200', 'ST_LossRegion', 'AM_CTE', a, 1000, 'RM_FIT', 0.0, F, 0, 200,   1, 'open lid, H = 200 mm');
    cases{end+1} = mk('K_cos',       L,               'AM_COS', 90, 1000, 'RM_FIT', 0.5, F, 0, H,    0, 'generic: cosine D, constant reflection 0.5');
    cases{end+1} = mk('K_cos_ero',   L,               'AM_COS', 90, 1000, 'RM_ERO', S.ero_A00, F, 0, H, 0, 'generic: cosine D, ERO reflection data');
end

function c = mk(name, lid, angmodel, ang, E, rmodel, A00, Dflux, seed, H, normal, desc)
    c.name = name; c.lid = lid; c.angmodel = angmodel; c.ang = ang; c.E = E; c.rmodel = rmodel;
    c.A00 = A00; c.Dflux = Dflux; c.seed = seed; c.H = H; c.normal = normal; c.desc = desc;
end


%% ---- .pf writer ---------------------------------------------------------------------
function write_pf(fname, c, S)
    T   = char(9);
    BAR = '} +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++';
    fid = fopen(fname, 'w');
    if fid < 0, error('cannot write %s', fname); end
    W = @(s) fprintf(fid, '%s\n', s);

    nst   = numel(S.strips);
    names = cell(1, nst);
    for k = 1:nst, names{k} = ['Bottom' upper(S.strips{k}(1)) S.strips{k}(2:end)]; end
    sides   = {'SideXm', 'SideXp', 'SideYm', 'SideYp'};
    surface = [names, sides, {'INJ'}];
    if strcmp(c.lid, 'ST_Transparent'), surface = [names, sides, {'INJ', 'Lid'}]; end
    X = S.halfx; Y = S.halfy; H = c.H;

    % ---- SECTION 00 ----
    W('{ SECTION 00: variables');
    W('# =====================');
    W(['d' T T '= 400']); W(['fe' T T '= 25']); W(['cu' T T '= 28']); W(['w' T T '= 42']);
    W(sprintf('PPS%s%s= %i', T, T, S.PPS));
    W(sprintf('PPC%s%s= %i', T, T, S.PPC));
    W(sprintf('Dflux%s= %.4e #cm^-2s^-1', T, c.Dflux));
    W('} +++++++++++++++++++++++++++++++++++++++'); W('#');

    % ---- SECTION 01 ----
    W('{ SECTION 01: schedule general');
    W('# =============================');
    W('# simulation');
    W(sprintf('TaskName%s%s%s%s= ITER_cav_%s', T, T, T, T, c.name));
    W(['suffix' T T T T '=']);
    W(sprintf('number_of_steps%s%s= %i', T, T, S.nsteps));
    W(sprintf('simulation_time_step %s= %.1f', T, S.dt));
    W(sprintf('integration_time_step %s= %.1f', T, S.dt));
    W(sprintf('random_seed %s%s= %i', T, T, c.seed));
    W('# physics');
    W('is_sputtering = 1'); W('is_chemical_erosion = 0'); W('chemical_erosion_yield	= 0.01');
    W('factor_phys = 1.'); W('factor_chem = 1.');
    W('# output');
    W(['output_each' T T '= 1']); W(['moutput_each' T '= 1']); W(['moutput_count' T '= 1']);
    W('} +++++++++++++++++++++++++++++++++++++++'); W('#');

    % ---- SECTION 02 (identical to FW17) ----
    L = {'{ SECTION 02: schedule sources', '# =============================', '# Source Types', ...
        'ST_Background	= 1', 'ST_Erosion		= 2', 'ST_External		= 3', 'ST_Global		= 4', ...
        '# Flux Types', 'FT_UNIFORM = 0', 'FT_LOADFIT = 1', 'FT_AUTOSIM = 2', 'FT_GLOBAL  = 4', ...
        '# Particle Origins', 'PO_USER = 0', 'PO_PHYS = 1', '#', ...
        'number_of_sources = 2', 'source[0] = BG', 'source[1] = gblPHYS', '# background (d)', ...
        'BG.enabled = 1', 'BG.type = @ST_Background', 'BG.surface = INJ', 'BG.elemcount = 1', ...
        'BG.element[0].code = @d', 'BG.[_d].ikeep = 0', 'BG.[_d].npart = @PPS', ...
        'BG.[_d].ftype = @FT_UNIFORM', 'BG.[_d].flux = @Dflux', 'BG.[_d].content[1] = 1', ...
        'BG.[_d].models[1] = mDbgn', '# physically sputtered', 'gblPHYS.enabled = @is_sputtering', ...
        'gblPHYS.type = @ST_Global', 'gblPHYS.flag = @PO_PHYS', 'gblPHYS.npartdef = @PPC', ...
        'gblPHYS.elemcount = 3', 'gblPHYS.element[0].code = @fe', 'gblPHYS.element[1].code = @cu', ...
        'gblPHYS.element[2].code = @w', 'gblPHYS.[fe].models[2] = mXsp', 'gblPHYS.[cu].models[2] = mXsp', ...
        'gblPHYS.[_w].models[2] = mXsp', '#'};
    cellfun(W, L); W(BAR); W('#');

    % ---- SECTION 03 ----
    L = {'{ SECTION 03: geometry', '# ====================', '# Surface Types', 'ST_LossRegion 	= -1', ...
        'ST_Transparent	= 0', 'ST_Normal		= 1', 'ST_Reflection	= 2', 'ST_Sticking		= 3', ...
        'ST_Periodic		= 4', '# Geometry Types', 'GT_PLANE		= 1', 'GT_QUAD			= 10', ...
        'GT_CYLINDER		= 2', 'GT_DISC			= 3', '#'};
    cellfun(W, L);
    W(sprintf('number_of_surfaces = %i', numel(surface))); W('#');
    for k = 1:numel(surface), W(sprintf('surface[%i] = %s', k-1, surface{k})); end
    W('#');
    cs = S.cellsize;
    wstrip = 2*X / nst;
    for k = 1:nst            % bottom strips: normal +z, e2 along +x
        x0 = -X + (k-1)*wstrip;
        print_plane(fid, names{k}, 'ST_Normal', [x0 0 0], [0 0 1], [1 0 0], wstrip, Y, ...
            ceil(2*Y/cs), ceil(wstrip/cs), S.strips{k});
    end
    % side walls: e2 along +z, normal into the box
    print_plane(fid, 'SideXm', 'ST_Normal', [-X 0 0], [+1 0 0], [0 0 1], H, Y, ceil(2*Y/cs), ceil(H/cs), S.side_mat);
    print_plane(fid, 'SideXp', 'ST_Normal', [+X 0 0], [-1 0 0], [0 0 1], H, Y, ceil(2*Y/cs), ceil(H/cs), S.side_mat);
    print_plane(fid, 'SideYm', 'ST_Normal', [0 -Y 0], [0 +1 0], [0 0 1], H, X, ceil(2*X/cs), ceil(H/cs), S.side_mat);
    print_plane(fid, 'SideYp', 'ST_Normal', [0 +Y 0], [0 -1 0], [0 0 1], H, X, ceil(2*X/cs), ceil(H/cs), S.side_mat);
    % lid = INJ: normal -z, one cell (as INJ of FW17); its type is the case parameter
    if strcmp(c.lid, 'ST_Transparent')
        % INJ is a transparent plane S.delta below a wall lid, so nothing can leave the box
        print_plane(fid, 'INJ', 'ST_Transparent', [-X 0 H-S.delta], [0 0 -1], [1 0 0], 2*X, Y, 1, 1, 'w');
        print_plane(fid, 'Lid', 'ST_Normal', [-X 0 H], [0 0 -1], [1 0 0], 2*X, Y, ceil(2*Y/cs), ceil(2*X/cs), S.lid_mat);
    else
        lidmat = 'w';
        if strcmp(c.lid, 'ST_Normal'), lidmat = S.lid_mat; end
        print_plane(fid, 'INJ', c.lid, [-X 0 H], [0 0 -1], [1 0 0], 2*X, Y, 1, 1, lidmat);
    end
    W(BAR); W('#');

    % ---- SECTION 05 (identical to FW17) ----
    L = {'{ SECTION 05: elements database', '# =============================', ...
        '# mass in a.m.u., atomic density in particles per cubic A, Esb in eV', 'number_of_elements = 4', ...
        'element[0]  = _d', 'element[1]	= _w', 'element[2]	= cu', 'element[3]	= fe', '#', ...
        'typename[0] = blk', 'typename[1] = _bg', 'typename[2] = ephys', '#', ...
        '# H - hydrogen							xx [H] xx', '[_h].code = 300', '[_h].mass = 1.0079', '[_h].z = 1', ...
        '[_h].atomic_density = 0.04231', '[_h].Esb = 2.25941', '[_h].weighted = no', ...
        '# D - deiterium							xx [D] xx', '[_d].code = 400', '[_d].mass = 2.0', '[_d].z = 1', ...
        '[_d].atomic_density = 0.04231', '[_d].Esb = 2.25941', '[_d].weighted = no', ...
        '# Fe - iron							xx [Fe] xx', '[fe].code = 25', '[fe].mass = 55.847', '[fe].z = 26', ...
        '[fe].atomic_density = 0.08491', '[fe].Esb = 4.30635', '[fe].weighted = yes', ...
        '# Cu - copper							xx [Cu] xx', '[cu].code = 28', '[cu].mass = 63.546', '[cu].z = 29', ...
        '[cu].atomic_density = 0.08486', '[cu].Esb = 3.49898', '[cu].weighted = yes', ...
        '# W - tungsten							xx [W] xx', '[_w].code = 42', '[_w].mass = 183.85', '[_w].z = 74', ...
        '[_w].atomic_density = 0.06306', '[_w].Esb = 8.82000', '[_w].print = yes', '[_w].weighted = yes', '#'};
    cellfun(W, L); W(BAR); W('#');

    % ---- SECTION 06 ----  (all metal reflection coefficients 0: sputtered atoms stick on first hit)
    L = {'{ SECTION 06: reflection coefficients fitting data and sputterign yields', ...
        '# ================================================', ...
        '# any-on-any reflection coefficient depending on energy and incident angle', ...
        '# index [0] corresponds to energy-dependence, index [1] - to angular-dependence', ...
        '# in [i][j] i corresponds to energy, j corresponds to angle', ...
        sprintf('[_d].segment[0][0].A[0][0] 	 = %.4f', c.A00), ...
        '[fe].segment[0][0].A[0][0] 	 = 0.0', '[cu].segment[0][0].A[0][0] 	 = 0.0', ...
        '[_w].segment[0][0].A[0][0] 	 = 0.0', '#', ...
        '# MD sticking and sputtering data (only for hydrocarbons based on Tichmann)', ...
        'MDStickFile = MD_sticking.m', 'MDSputtFile = MD_sputtering.m', '#', ...
        '# sputter yields in case no Eckstein or old ERO data available (0.0 as default)', ...
        '[_d]->[_w].Y = 0.0', '[_d]->[fe].Y = 0.0', '[_d]->[cu].Y = 0.0', '#', ...
        '# and so on - defaults are 0.0 even if there is no corresponding line!', '#'};
    cellfun(W, L); W(BAR); W('#');

    % ---- SECTION 07 ----
    L = {'{ SECTION 07: models', '# ================================================', '# energy models', ...
        'EM_EXT = -3', 'EM_CTE = 0', 'EM_MAX = 1', 'EM_THO = 2', 'EM_ERO = 3', 'EM_EMD = 4', 'EM_ARB = 5', ...
        'EM_OLD = 6', 'EM_FRA = 7', 'EM_CXN = 8', ...
        '# angular models', 'AM_EXT = -3', 'AM_CTE = 10', 'AM_CTE1 = 11', 'AM_CTE2 = 12', 'AM_ISO = 1', ...
        'AM_COS = 2', 'AM_SPE = 3', 'AM_ARB = 5', 'AM_ERO = 6', 'AM_EMD = 7', '# reflection models', ...
        'RM_CTE = 0', 'RM_FIT = 1', 'RM_ERO = 3', 'RM_EMD = 4', 'RM_ARB = 5', '#', '# D bg neutrals', ...
        'mDef.RNmain_model = @RM_FIT', 'mDef.RNfall_model = @RM_FIT', 'mDef.Einj_model = @EM_CTE', ...
        'mDef.Einj_value = 10.0', 'mDef.Ainj_model = @AM_ISO', 'mDef.Ainj_value = 90.0', ...
        '# indicate which models to use for reflection if RM_EMD and RM_ERO cannot be applied', ...
        'mDef.Eref_model = @EM_OLD', 'mDef.Eref_value = 0.0', 'mDef.Aref_model = @AM_COS', ...
        'mDef.Aref_value = 90.0', '#', '# D bg neutrals (set per case)', ...
        sprintf('mDbgn.RNmain_model = @%s', c.rmodel), 'mDbgn.RNfall_model = @RM_FIT', ...
        'mDbgn.Einj_model = @EM_CTE', sprintf('mDbgn.Einj_value = %.1f', c.E), ...
        sprintf('mDbgn.Ainj_model = @%s', c.angmodel), sprintf('mDbgn.Ainj_value = %.1f', c.ang), ...
        '# indicate which models to use for reflection if RM_EMD and RM_ERO cannot be applied', ...
        'mDbgn.Eref_model = @EM_OLD', 'mDbgn.Eref_value = 0.3', 'mDbgn.Aref_model = @AM_COS', ...
        'mDbgn.Aref_value = 90.0', '#', '# Be, W, Cu physically sputtered', ...
        'mXsp.RNmain_model = @RM_FIT', 'mXsp.RNfall_model = @RM_FIT', 'mXsp.Einj_model = @EM_CTE', ...
        'mXsp.Einj_value = 10.0', 'mXsp.Ainj_model = @AM_COS', 'mXsp.Ainj_value = 90.0', ...
        '# indicate which models to use for reflection if RM_EMD and RM_ERO cannot be applied', ...
        'mXsp.Eref_model = @EM_FRA', 'mXsp.Eref_value = 0.3', 'mXsp.Aref_model = @AM_COS', ...
        'mXsp.Aref_value = 90.0', '#', '# BeD2 chemically eroded', 'mBeD2ch.RNmain_model = @RM_FIT', ...
        'mBeD2ch.RNfall_model = @RM_FIT', 'mBeD2ch.Einj_model = @EM_CTE', 'mBeD2ch.Einj_value = 0.05', ...
        'mBeD2ch.Ainj_model = @AM_ISO', 'mBeD2ch.Ainj_value = 90.0', ...
        '# indicate which models to use for reflection if RM_EMD and RM_ERO cannot be applied', ...
        'mBeD2ch.Eref_model = @EM_CTE', 'mBeD2ch.Eref_value = 0.05', 'mBeD2ch.Aref_model = @AM_SPE', ...
        'mBeD2ch.Aref_value = 90.0', '#'};
    cellfun(W, L); W(BAR); W('#'); W('# FILE END');
    fclose(fid);
end


%% ---- surface printer (same layout as printsidesurface / printINJsurface of FW17) --------
function print_plane(fid, name, stype, O, e0, e2, len2, half1, m1, m2, mater)
    % O: origin; e0: normal into the box; e2: tangent along which lim[2] runs (0..len2);
    % e1 = e2 x e0 (FW17 rule); lim[1] runs -half1..+half1 around O along e1
    e1 = cross(e2, e0);
    fprintf(fid, '%s.geometry\t= @GT_PLANE\n', name);
    fprintf(fid, '%s.type\t= @%s\n', name, stype);
    fprintf(fid, '%s.O\t= %.8f %.8f %.8f\n', name, O(1), O(2), O(3));
    fprintf(fid, '%s.e[0]\t= %.8f %.8f %.8f\n', name, e0(1), e0(2), e0(3));
    fprintf(fid, '%s.e[1]\t= %.8f %.8f %.8f\n', name, e1(1), e1(2), e1(3));
    fprintf(fid, '%s.e[2]\t= %.8f %.8f %.8f\n', name, e2(1), e2(2), e2(3));
    fprintf(fid, '%s.lim[1].min\t= %.8f\n', name, -half1);
    fprintf(fid, '%s.lim[1].max\t= %.8f\n', name, half1);
    fprintf(fid, '%s.lim[2].min\t= 0\n', name);
    fprintf(fid, '%s.lim[2].max\t= %.8f\n', name, len2);
    fprintf(fid, '%s.m[1]\t= %i\n', name, m1);
    fprintf(fid, '%s.m[2]\t= %i\n', name, m2);
    fprintf(fid, '%s.CR[0].ilayer.element[0].code = @%s\n', name, mater);
    fprintf(fid, '%s.CR[0].blayer.element[0].code = @%s\n', name, mater);
    fprintf(fid, '#\n');
end
