function input_flatplate(outdir)
% 3D-GAPS input generator: flat-plate benchmark (single D flux, analytic reference).
%
% Based on input_gapFW17_panels.m and input_FW17.pf. The whole .pf is written by this
% file (no inputstart/inputshort/inputupper/inputend templates are read), so the
% sections 00-03 and 05-07 below are copies of input_FW17.pf with the changes listed in
% "what differs from FW17". Run it in MATLAB (R2016b or later) or in Octave:
%
%     input_flatplate            % writes into the current folder
%     input_flatplate('cases')   % writes into the folder 'cases' (created if missing)
%
% Output:  input_flat_<case>.pf for every case in define_cases(), and cases.csv
%          (one line per case, read by flatplate_check.py and run_flat_cases.sh)
%
% Geometry (units mm; x across, y along, z up; same axes as FW17):
%   INJ        plane at z = height, x = -halfx..halfx, y = -halfy..halfy, ST_LossRegion
%   Plate*     coplanar strips at z = 0, equal width, one per material in S.strips,
%              normal +z. The strips do not see each other, so W, Cu and Fe are
%              tested in one run.
%   PeriodicWallFront/Back   y = -halfy / +halfy, copied from FW17
%   PeriodicSideL/R          x = -halfx / +halfx, built by analogy to the y pair
%                            [Unverified: the x pair has not been run in 3D-GAPS]
%
% What differs from FW17 (everything else is copied):
%   - 24 wall surfaces replaced by the plate strips; INJ is 2*halfx wide
%   - mDbgn energy, angle and reflection models are set per case
%   - [_d].segment[0][0].A[0][0] is set per case (constant D reflection under RM_FIT)
%   - the label typo '[w_]' of line 546 is NOT reproduced (S.w_typo = true restores it)
%
% Abbreviations: INJ injection plane (also loss surface), EM_CTE constant energy,
% EM_TAB energy drawn from cxn_tab.dat, AM_CTE constant angle, RM_FIT constant or
% fitted reflection coefficient, RM_ERO reflection coefficient from ERO data,
% PPS / PPC test particles per step / per wall cell.

if nargin < 1, outdir = pwd; end
if ~exist(outdir, 'dir'), mkdir(outdir); end

%% ---- settings -----------------------------------------------------------------------
S.Dflux      = 8.7607e+15;          % cm^-2 s^-1, FWP17 value of FW17 (cxn_tab.dat integral)
S.halfx      = 50;                  % mm, half width of plate and INJ
S.halfy      = 50;                  % mm, half length in y (FW17 uses 50)
S.height     = 20;                  % mm, INJ height above the plate
S.cellsize   = 0.8;                 % mm, as in FW17
S.strips     = {'w', 'cu', 'fe'};   % materials, equal widths, left to right
S.PPS        = 100000;              % as in FW17
S.PPC        = 500;                 % as in FW17
S.nsteps     = 20;                  % FW17 used 1000; 20 steps are enough here
S.dt         = 1.0;                 % s per step
S.ang_normal = 0;                   % mDbgn.Ainj_value (deg) that means NORMAL incidence
                                    % under AM_CTE. [Unverified] 0 if measured from the
                                    % surface normal, 90 if measured from the surface.
                                    % Decide with cases P0 and P90 (see PROCEDURE_ko.md).
S.ero_A00    = 0.5;                 % [_d] A[0][0] used as fallback under RM_ERO (FW17 value)
S.w_typo     = false;               % true: write '[w_]' as in line 546 of input_FW17.pf

cases = define_cases(S);
ncase = numel(cases);
area_cm2 = (2*S.halfx) * (2*S.halfy) / 100;      % mm^2 -> cm^2

fcsv = fopen(fullfile(outdir, 'cases.csv'), 'w');
fprintf(fcsv, 'name,TaskName,E_eV,ang_deg,angmodel,emodel,rmodel,A00,Rexp,Dflux,nsteps,seed,area_cm2,dt,strips,desc\n');
for i = 1:ncase
    c = cases{i};
    write_pf(fullfile(outdir, ['input_flat_' c.name '.pf']), c, S);
    if strcmp(c.rmodel, 'RM_FIT'), Rexp = sprintf('%.4f', c.A00); else, Rexp = 'NaN'; end
    fprintf(fcsv, '%s,ITER_flat_%s,%g,%g,%s,%s,%s,%.4f,%s,%.4e,%i,%i,%g,%g,%s,"%s"\n', ...
        c.name, c.name, c.E, c.ang, c.angmodel, c.emodel, c.rmodel, c.A00, Rexp, ...
        c.Dflux, S.nsteps, c.seed, area_cm2, S.dt, strjoin(S.strips, '+'), c.desc);
    fprintf('written input_flat_%s.pf   %s\n', c.name, c.desc);
end
fclose(fcsv);
fprintf('written cases.csv (%i cases)\n', ncase);
fprintf('INJ area = %.4f cm^2, D injected per step = Dflux*area*dt = %.4e atoms (Dflux %.4e)\n', ...
    area_cm2, S.Dflux*area_cm2*S.dt, S.Dflux);
end


%% ---- case list ----------------------------------------------------------------------
function cases = define_cases(S)
    a = S.ang_normal;
    F = S.Dflux;
    cases = {};
    %          name        E     angle  angmodel   emodel    rmodel    A00   Dflux  seed  description
    cases{end+1} = mk('P0',        1000, 0,   'AM_CTE', 'EM_CTE', 'RM_ERO', S.ero_A00, F,   0, 'angle probe, value 0, RM_ERO');
    cases{end+1} = mk('P90',       1000, 90,  'AM_CTE', 'EM_CTE', 'RM_ERO', S.ero_A00, F,   0, 'angle probe, value 90, RM_ERO');
    cases{end+1} = mk('A100',       100, a,   'AM_CTE', 'EM_CTE', 'RM_FIT', 0.0,       F,   0, 'no reflection, 100 eV (below W threshold)');
    cases{end+1} = mk('A300',       300, a,   'AM_CTE', 'EM_CTE', 'RM_FIT', 0.0,       F,   0, 'no reflection, 300 eV');
    cases{end+1} = mk('A1000',     1000, a,   'AM_CTE', 'EM_CTE', 'RM_FIT', 0.0,       F,   0, 'no reflection, 1000 eV');
    cases{end+1} = mk('A3000',     3000, a,   'AM_CTE', 'EM_CTE', 'RM_FIT', 0.0,       F,   0, 'no reflection, 3000 eV');
    cases{end+1} = mk('A1000_R25', 1000, a,   'AM_CTE', 'EM_CTE', 'RM_FIT', 0.25,      F,   0, 'constant reflection 0.25, 1000 eV');
    cases{end+1} = mk('A1000_x2',  1000, a,   'AM_CTE', 'EM_CTE', 'RM_FIT', 0.0,     2*F,   0, 'flux doubled (linearity)');
    cases{end+1} = mk('A1000_s1',  1000, a,   'AM_CTE', 'EM_CTE', 'RM_FIT', 0.0,       F,   1, 'random seed 1');
    cases{end+1} = mk('A1000_s2',  1000, a,   'AM_CTE', 'EM_CTE', 'RM_FIT', 0.0,       F,   2, 'random seed 2');
    cases{end+1} = mk('B100',       100, a,   'AM_CTE', 'EM_CTE', 'RM_ERO', S.ero_A00, F,   0, 'ERO reflection, 100 eV');
    cases{end+1} = mk('B1000',     1000, a,   'AM_CTE', 'EM_CTE', 'RM_ERO', S.ero_A00, F,   0, 'ERO reflection, 1000 eV');
    cases{end+1} = mk('E_TAB',        0, a,   'AM_CTE', 'EM_TAB', 'RM_FIT', 0.0,       F,   0, 'FWP17 spectrum from cxn_tab.dat, no reflection');
end

function c = mk(name, E, ang, angmodel, emodel, rmodel, A00, Dflux, seed, desc)
    c.name = name; c.E = E; c.ang = ang; c.angmodel = angmodel; c.emodel = emodel;
    c.rmodel = rmodel; c.A00 = A00; c.Dflux = Dflux; c.seed = seed; c.desc = desc;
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
    for k = 1:nst, names{k} = ['Plate' upper(S.strips{k}(1)) S.strips{k}(2:end)]; end
    surface = [{'PeriodicWallFront', 'PeriodicSideL', 'PeriodicSideR'}, names, {'INJ', 'PeriodicWallBack'}];
    X = S.halfx; Y = S.halfy; H = S.height;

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
    W(sprintf('TaskName%s%s%s%s= ITER_flat_%s', T, T, T, T, c.name));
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

    % ---- SECTION 02 ----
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
    % plate strips, left to right, equal width
    wstrip = 2*X / nst;
    for k = 1:nst
        x0 = -X + (k-1)*wstrip;
        print_plane(fid, names{k}, 'ST_Normal', [x0 0 0], [0 0 1], [1 0 0], wstrip, Y, ...
            ceil(wstrip/S.cellsize), S.strips{k});
    end
    print_plane(fid, 'INJ', 'ST_LossRegion', [-X 0 H], [0 0 -1], [1 0 0], 2*X, Y, 1, 'w');
    print_periodic(fid, 'PeriodicWallFront', 'PeriodicWallBack', ...
        [0 -Y 0], [0 +1 0], [0 0 +1], [+1 0 0], H, -X, X);
    print_periodic(fid, 'PeriodicWallBack', 'PeriodicWallFront', ...
        [0 +Y 0], [0 -1 0], [0 0 +1], [-1 0 0], H, -X, X);
    print_periodic(fid, 'PeriodicSideL', 'PeriodicSideR', ...
        [-X 0 0], [+1 0 0], [0 0 +1], [0 -1 0], H, -Y, Y);
    print_periodic(fid, 'PeriodicSideR', 'PeriodicSideL', ...
        [+X 0 0], [-1 0 0], [0 0 +1], [0 +1 0], H, -Y, Y);
    W(BAR); W('#');

    % ---- SECTION 05 ----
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

    % ---- SECTION 06 ----
    wlabel = '[_w]'; if S.w_typo, wlabel = '[w_]'; end
    L = {'{ SECTION 06: reflection coefficients fitting data and sputterign yields', ...
        '# ================================================', ...
        '# any-on-any reflection coefficient depending on energy and incident angle', ...
        '# index [0] corresponds to energy-dependence, index [1] - to angular-dependence', ...
        '# in [i][j] i corresponds to energy, j corresponds to angle', ...
        sprintf('[_d].segment[0][0].A[0][0] 	 = %.4f', c.A00), ...
        '[fe].segment[0][0].A[0][0] 	 = 0.0', '[cu].segment[0][0].A[0][0] 	 = 0.0', ...
        [wlabel '.segment[0][0].A[0][0] 	 = 0.0'], '#', ...
        '# MD sticking and sputtering data (only for hydrocarbons based on Tichmann)', ...
        'MDStickFile = MD_sticking.m', 'MDSputtFile = MD_sputtering.m', '#', ...
        '# sputter yields in case no Eckstein or old ERO data available (0.0 as default)', ...
        '[_d]->[_w].Y = 0.0', '[_d]->[fe].Y = 0.0', '[_d]->[cu].Y = 0.0', '#', ...
        '# and so on - defaults are 0.0 even if there is no corresponding line!', '#'};
    cellfun(W, L); W(BAR); W('#');

    % ---- SECTION 07 ----
    L = {'{ SECTION 07: models', '# ================================================', '# energy models', ...
        'EM_EXT = -3', 'EM_CTE = 0', 'EM_MAX = 1', 'EM_THO = 2', 'EM_ERO = 3', 'EM_EMD = 4', 'EM_ARB = 5', ...
        'EM_OLD = 6', 'EM_FRA = 7', 'EM_CXN = 8'};
    if strcmp(c.emodel, 'EM_TAB'), L{end+1} = 'EM_TAB = 10'; end
    L = [L, {'# angular models', 'AM_EXT = -3', 'AM_CTE = 10', 'AM_CTE1 = 11', 'AM_CTE2 = 12', 'AM_ISO = 1', ...
        'AM_COS = 2', 'AM_SPE = 3', 'AM_ARB = 5', 'AM_ERO = 6', 'AM_EMD = 7', '# reflection models', ...
        'RM_CTE = 0', 'RM_FIT = 1', 'RM_ERO = 3', 'RM_EMD = 4', 'RM_ARB = 5', '#', '# D bg neutrals', ...
        'mDef.RNmain_model = @RM_FIT', 'mDef.RNfall_model = @RM_FIT', 'mDef.Einj_model = @EM_CTE', ...
        'mDef.Einj_value = 10.0', 'mDef.Ainj_model = @AM_ISO', 'mDef.Ainj_value = 90.0', ...
        '# indicate which models to use for reflection if RM_EMD and RM_ERO cannot be applied', ...
        'mDef.Eref_model = @EM_OLD', 'mDef.Eref_value = 0.0', 'mDef.Aref_model = @AM_COS', ...
        'mDef.Aref_value = 90.0', '#', '# D bg neutrals (set per case)', ...
        sprintf('mDbgn.RNmain_model = @%s', c.rmodel), 'mDbgn.RNfall_model = @RM_FIT', ...
        sprintf('mDbgn.Einj_model = @%s', c.emodel), ...
        sprintf('mDbgn.Einj_value = %.1f', max(c.E, 10)), ...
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
        'mBeD2ch.Aref_value = 90.0', '#'}];
    cellfun(W, L); W(BAR); W('#'); W('# FILE END');
    fclose(fid);
end


%% ---- surface printers (same layout as printsidesurface / printINJsurface of FW17) ------
function print_plane(fid, name, stype, O, e0, e2, len, ylen, ncell, mater)
    e1 = cross(e2, e0);
    fprintf(fid, '%s.geometry\t= @GT_PLANE\n', name);
    fprintf(fid, '%s.type\t= @%s\n', name, stype);
    fprintf(fid, '%s.O\t= %.8f %.8f %.8f\n', name, O(1), O(2), O(3));
    fprintf(fid, '%s.e[0]\t= %.8f %.8f %.8f\n', name, e0(1), e0(2), e0(3));
    fprintf(fid, '%s.e[1]\t= %.8f %.8f %.8f\n', name, e1(1), e1(2), e1(3));
    fprintf(fid, '%s.e[2]\t= %.8f %.8f %.8f\n', name, e2(1), e2(2), e2(3));
    fprintf(fid, '%s.lim[1].min\t= %.8f\n', name, -ylen);
    fprintf(fid, '%s.lim[1].max\t= %.8f\n', name, ylen);
    fprintf(fid, '%s.lim[2].min\t= 0\n', name);
    fprintf(fid, '%s.lim[2].max\t= %.8f\n', name, len);
    fprintf(fid, '%s.m[1]\t= 1\n', name);
    fprintf(fid, '%s.m[2]\t= %i\n', name, ncell);
    fprintf(fid, '%s.CR[0].ilayer.element[0].code = @%s\n', name, mater);
    fprintf(fid, '%s.CR[0].blayer.element[0].code = @%s\n', name, mater);
    fprintf(fid, '#\n');
end

function print_periodic(fid, name, partner, O, e0, e1, e2, zmax, l2min, l2max)
    % one periodic plane; e2 = e0 x e1 as in the FW17 y pair; tp.I = -1 1 -1 as in FW17
    if any(abs(cross(e0, e1) - e2) > 1e-12), error('%s: e2 is not e0 x e1', name); end
    fprintf(fid, '%s.geometry\t= @GT_PLANE\n', name);
    fprintf(fid, '%s.type\t= @ST_Periodic\n', name);
    fprintf(fid, '%s.O\t    = %.8g %.8f %.8g\n', name, O(1), O(2), O(3));
    fprintf(fid, '%s.e[0]\t= %s\n', name, vec(e0));
    fprintf(fid, '%s.e[1]\t= %s\n', name, vec(e1));
    fprintf(fid, '%s.e[2]\t= %s\n', name, vec(e2));
    fprintf(fid, '%s.lim[1].min\t= 0\n', name);
    fprintf(fid, '%s.lim[1].max\t= %.8f\n', name, zmax);
    fprintf(fid, '%s.lim[2].min\t= %.8f\n', name, l2min);
    fprintf(fid, '%s.lim[2].max\t= %.8f\n', name, l2max);
    fprintf(fid, '%s.m[1]\t= 1\n', name);
    fprintf(fid, '%s.m[2]\t= 1\n', name);
    fprintf(fid, '%s.tp.name = %s\n', name, partner);
    fprintf(fid, '%s.tp.C\t\t= 0 0 0\n', name);
    fprintf(fid, '%s.tp.I\t\t= -1 1 -1\n', name);
    fprintf(fid, '#\n');
end

function s = vec(v)
    % '0 +1 0' style, as in the FW17 periodic planes
    c = cell(1, 3);
    for k = 1:3
        if v(k) == 0, c{k} = '0'; else, c{k} = sprintf('%+d', round(v(k))); end
    end
    s = strjoin(c, ' ');
end
