function [headmodel, grid, atlas, masks, used_method, figQA] = ...
    prepare_ctx_grid_and_QA(P, elec, ft_path, spm_path, lh_file, rh_file)
% PREPARE_CTX_GRID_AND_QA
%   Loads the FieldTrip standard BEM / 10mm grid, then
%   . masks gray matter using the SPM TPM
%   . detects cerebellum voxels using AAL (exclude/include controlled by P.include_cerebellum)
%   . restricts to cortex using Harvard-Oxford (falling back to white-matter surface distance if unavailable)
%   . excludes subcortical voxels using HO subcortical (safety net)
%   . applies one more safety net using AAL
% to finalize grid.inside, and plots QA (BEM + electrodes + inside).
%
% Inputs
%   P          : struct (gm_thresh, include_cerebellum, ctx_maxdist_mm, show_QA_plots, etc.)
%   elec       : electrode structure already processed by ft_electroderealign (assumes coordsys=ctf / unit=mm)
%   ft_path    : path to FieldTrip
%   spm_path   : path to SPM (uses TPM.nii)
%   lh_file    : FreeSurfer left-hemisphere pial (used for the fallback distance calculation; optional)
%   rh_file    : FreeSurfer right-hemisphere pial (same as above)
%
% Outputs
%   headmodel  : FieldTrip BEM volume
%   grid       : 10mm sourcemodel (.inside is the final inside)
%   atlas      : AAL atlas structure (can be reused downstream)
%   masks      : struct('gm_mask','cereb_mask','ctx_mask','subc_mask')
%   used_method: 'harvard-oxford' or 'distance-ft'
%   figQA      : QA figure handle ([] if plotting is disabled)

% ------- defaults -------
if ~isfield(P, 'gm_thresh'),         P.gm_thresh = 0.30; end
if ~isfield(P, 'include_cerebellum'),P.include_cerebellum = false; end
if ~isfield(P, 'ctx_maxdist_mm'),    P.ctx_maxdist_mm = 6; end
if ~isfield(P, 'show_QA_plots'),     P.show_QA_plots = true; end

figQA = [];




% ------- 1) BEM and 10mm grid -------
headmodel = ft_convert_units( ...
    load(fullfile(ft_path,'template','headmodel','standard_bem.mat'),'vol').vol, 'mm');
grid = ft_convert_units( ...
    load(fullfile(ft_path,'template','sourcemodel','standard_sourcemodel3d10mm.mat'),'sourcemodel').sourcemodel, 'mm');

% ------- 2) gray-matter mask (SPM TPM #1) -------
gm_file = fullfile(spm_path,'tpm','TPM.nii'); % 1st component (gray matter)
gm_mri  = ft_convert_units(ft_read_mri(gm_file), 'mm');
gm_mri.anatomy = squeeze(gm_mri.anatomy(:,:,:,1));
gm_mri.coordsys = 'mni';
cfg = []; cfg.parameter = 'anatomy'; cfg.interpmethod = 'nearest'; cfg.coordsys = 'mni';
gm_resliced = ft_volumereslice(cfg, gm_mri);

gm_val = zeros(size(grid.pos,1),1);
for i = 1:size(grid.pos,1)
    vox = round(gm_resliced.transform \ [grid.pos(i,:) 1]');
    if all(vox(1:3)>0) && vox(1)<=size(gm_resliced.anatomy,1) ...
                      && vox(2)<=size(gm_resliced.anatomy,2) ...
                      && vox(3)<=size(gm_resliced.anatomy,3)
        gm_val(i) = gm_resliced.anatomy(vox(1),vox(2),vox(3));
    end
end
gm_mask = grid.inside & (gm_val > P.gm_thresh);

% ------- 3) detect cerebellum voxels using the AAL atlas -------
    if ~exist('atlas','var') || isempty(atlas)
        atlas = ft_read_atlas(fullfile(ft_path,'template','atlas','aal','ROI_MNI_V4.nii'));
        atlas = ft_convert_units(atlas,'mm');
    end

if isfield(atlas,'tissuelabel'), atlas_labels = atlas.tissuelabel; labelvol = atlas.tissue;
elseif isfield(atlas,'parcellationlabel'), atlas_labels = atlas.parcellationlabel; labelvol = atlas.parcellation;
else, error('Could not find a label field in the AAL atlas'); end
atlas_labels = string(atlas_labels);
is_cereb_lbl = contains(lower(atlas_labels),'cerebel') | contains(lower(atlas_labels),'vermis');
cereb_ids    = find(is_cereb_lbl);

cereb_mask = false(size(grid.pos,1),1);
for i = 1:size(grid.pos,1)
    vox = round(atlas.transform \ [grid.pos(i,:) 1]');
    if all(vox(1:3)>0) && vox(1)<=size(labelvol,1) ...
                      && vox(2)<=size(labelvol,2) ...
                      && vox(3)<=size(labelvol,3)
        labid = double(labelvol(vox(1),vox(2),vox(3)));
        if labid>0 && any(labid==cereb_ids), cereb_mask(i) = true; end
    end
end

% ------- 4) cortex mask (Harvard-Oxford preferred -> distance fallback) -------
used_method = 'harvard-oxford';
npos = size(grid.pos,1);
ctx_mask = false(npos,1);

% Harvard–Oxford Cortical
ho_cand = { ...
    fullfile(ft_path,'template','atlas','harvardoxford','HarvardOxford-cort-maxprob-thr25-1mm.nii.gz'), ...
    fullfile(ft_path,'template','atlas','harvardoxford','HarvardOxford-cort-maxprob-thr25-2mm.nii.gz')};
ho_file = '';
for f = ho_cand
    if exist(f{1},'file'), ho_file = f{1}; break; end
end

try
    if ~isempty(ho_file)
        ho = ft_read_atlas(ho_file); ho = ft_convert_units(ho,'mm');
        labelvol_ho = []; 
        if isfield(ho,'parcellation'), labelvol_ho = ho.parcellation; 
        elseif isfield(ho,'tissue'),   labelvol_ho = ho.tissue; end
        if ~isempty(labelvol_ho)
            for i = 1:npos
                vx = round(ho.transform \ [grid.pos(i,:) 1]');
                if all(vx(1:3)>0) && vx(1)<=size(labelvol_ho,1) ...
                                  && vx(2)<=size(labelvol_ho,2) ...
                                  && vx(3)<=size(labelvol_ho,3)
                    ctx_mask(i) = (labelvol_ho(vx(1),vx(2),vx(3)) > 0);
                end
            end
        end
    else
        used_method = 'distance-ft';
    end
catch
    used_method = 'distance-ft';
end

% Fallback: FieldTrip white-matter surface proximity distance
if ~any(ctx_mask)
    try
        [bndL, bndR] = load_both_surfaces_flexible( ...
            fullfile(ft_path,'template','anatomy','surface_white_both.mat'), ...
            lh_file, rh_file);
        V  = double([bndL.pos; bndR.pos]);
        dthr = P.ctx_maxdist_mm;
        try
            mdl = KDTreeSearcher(V);
            [~, dmin] = knnsearch(mdl, double(grid.pos));
        catch
            idx_nn = dsearchn(V, double(grid.pos));
            dmin   = sqrt(sum((double(grid.pos) - V(idx_nn,:)).^2, 2));
        end
        ctx_mask    = (dmin <= dthr);
        used_method = 'distance-ft';
    catch ME
        warning('Distance-based cortex mask failed: %s', ME.message);
        ctx_mask = false(npos,1);
    end
end

% ------- 5) exclude subcortical voxels using HO subcortical (safety net) -------
subc_mask = false(npos,1);
ho_sub_cand = { ...
    fullfile(ft_path,'template','atlas','harvardoxford','HarvardOxford-sub-maxprob-thr25-1mm.nii.gz'), ...
    fullfile(ft_path,'template','atlas','harvardoxford','HarvardOxford-sub-maxprob-thr25-1mm.nii'), ...
    fullfile(ft_path,'template','atlas','harvardoxford','HarvardOxford-sub-maxprob-thr25-2mm.nii.gz')};
ho_sub_file = '';
for f = ho_sub_cand
    if exist(f{1},'file'), ho_sub_file = f{1}; break; end
end
if ~isempty(ho_sub_file)
    try
        ho_sub = ft_read_atlas(ho_sub_file); ho_sub = ft_convert_units(ho_sub,'mm');
        lv = []; if isfield(ho_sub,'parcellation'), lv = ho_sub.parcellation; elseif isfield(ho_sub,'tissue'), lv = ho_sub.tissue; end
        if ~isempty(lv)
            for i = find(ctx_mask).'
                vx = round(ho_sub.transform \ [grid.pos(i,:) 1]');
                if all(vx(1:3)>0) && vx(1)<=size(lv,1) && vx(2)<=size(lv,2) && vx(3)<=size(lv,3)
                    subc_mask(i) = (lv(vx(1),vx(2),vx(3)) > 0);
                end
            end
        end
    catch ME
        warning('HO subcortical exclusion failed: %s', ME.message);
    end
end

% ------- 6) final inside (switch cerebellum inclusion/exclusion) -------
if P.include_cerebellum
    % adopt cortex OR cerebellum (subcortical still excluded)
    grid.inside = (gm_mask & (ctx_mask | cereb_mask) & ~subc_mask);
else
    % default: exclude cerebellum, cortex only
    grid.inside = (gm_mask & ~cereb_mask & ctx_mask & ~subc_mask);
end

% ------- 7) additional AAL safety net (remove any remaining subcortical/cerebellar voxels from inside) -------
try
    if isfield(atlas,'tissuelabel')
        atlas_labels2 = string(atlas.tissuelabel);
    elseif isfield(atlas,'parcellationlabel')
        atlas_labels2 = string(atlas.parcellationlabel);
    else
        atlas_labels2 = strings(0,1);
    end
    if isfield(atlas,'tissue'), labelvol2 = atlas.tissue;
    elseif isfield(atlas,'parcellation'), labelvol2 = atlas.parcellation;
    else, labelvol2 = []; end

    bad_idx = false(size(grid.inside));
    if ~isempty(labelvol2) && ~isempty(atlas_labels2)
        if P.include_cerebellum
            kw_sub = ["thalamus","caudate","putamen","pallidum","hippocampus","amygdala","accumbens","ventraldc"];
        else
            kw_sub = ["thalamus","caudate","putamen","pallidum","hippocampus","amygdala","accumbens","ventraldc","cerebel","vermis"];
        end
        for ii = find(grid.inside).'
            vx = round(atlas.transform \ [grid.pos(ii,:) 1]');
            if all(vx(1:3)>0) && vx(1)<=size(labelvol2,1) && vx(2)<=size(labelvol2,2) && vx(3)<=size(labelvol2,3)
                id = double(labelvol2(vx(1),vx(2),vx(3)));
                if id>0 && id<=numel(atlas_labels2)
                    if any(contains(lower(atlas_labels2(id)), kw_sub))
                        bad_idx(ii) = true;
                    end
                end
            end
        end
    end
    if any(bad_idx & grid.inside)
        nrm = nnz(bad_idx & grid.inside);
        grid.inside(bad_idx) = false;
        warning('AAL safety: removed %d subcortical/cerebellar voxels from inside.', nrm);
    end
catch ME
    warning('AAL safety removal failed: %s', ME.message);
end

fprintf('CTX mask method: %s | kept %d / %d voxels (inside) | include_cerebellum=%d\n', ...
    used_method, nnz(grid.inside), numel(grid.inside), P.include_cerebellum);

% ------- 8) QA: BEM + Electrodes + GM(ctx) voxels -------
if P.show_QA_plots
    try
        figQA = figure('Name','BEM + Electrodes + GM(ctx) voxels'); hold on;
        try
            ft_plot_headmodel(headmodel, 'facealpha', 0.05, 'edgecolor', [0.6 0.6 0.6]);
        catch
            ft_plot_vol(headmodel, 'facealpha', 0.05, 'edgecolor', 'none');
        end
        ft_plot_sens(elec, 'label','on','style','.k','marker','o','markersize',8);
        ft_plot_mesh(grid.pos(grid.inside,:), 'vertexcolor', 'r');
        title('BEM + Electrodes + GM cortex voxels'); axis equal; view(3);
        camlight; lighting gouraud; material dull; rotate3d on; hold off;
    catch ME
        warning('Failed to render the QA 3D figure: %s', ME.message);
        figQA = [];
    end
end

% masks to return
masks = struct('gm_mask',gm_mask, 'cereb_mask',cereb_mask, ...
               'ctx_mask',ctx_mask, 'subc_mask',subc_mask);

% ---- local function: flexible loader for the white-matter surfaces ----
function [bndL, bndR] = load_both_surfaces_flexible(ft_white_both_mat, lh_file_in, rh_file_in)
    bndL = []; bndR = [];
    if exist(ft_white_both_mat, 'file')
        S = load(ft_white_both_mat);
        if isfield(S,'bnd')
            if numel(S.bnd) >= 2, bndL = S.bnd(1); bndR = S.bnd(2);
            else, bndL = S.bnd; bndR = S.bnd; end
        elseif isfield(S,'mesh')
            if iscell(S.mesh)
                if numel(S.mesh) >= 2, bndL = S.mesh{1}; bndR = S.mesh{2};
                else, bndL = S.mesh{1}; bndR = S.mesh{1}; end
            else, bndL = S.mesh; bndR = S.mesh;
            end
        elseif isfield(S,'pos') && isfield(S,'tri')
            bndL = S; bndR = S;
        else
            % best-effort search
            fns = fieldnames(S);
            for i = 1:numel(fns)
                val = S.(fns{i});
                if isstruct(val) && all(isfield(val, {'pos','tri'}))
                    if isempty(bndL), bndL = val; else, bndR = val; break; end
                elseif iscell(val) && ~isempty(val) && isstruct(val{1}) && all(isfield(val{1},{'pos','tri'}))
                    if numel(val) >= 2, bndL = val{1}; bndR = val{2}; break;
                    else, bndL = val{1}; bndR = val{1}; break;
                    end
                end
            end
        end
    end
    % fall back to FreeSurfer pial if not obtainable from the template / only one side is available
    if isempty(bndL) || isempty(bndR)
        if ~(exist('read_surf','file')==2)
            error('read_surf not found (the FreeSurfer MATLAB function is not on the path).');
        end
        if ~(exist(lh_file_in,'file') && exist(rh_file_in,'file'))
            error('FreeSurfer pial not found. lh:%s / rh:%s', lh_file_in, rh_file_in);
        end
        [vlh, flh] = read_surf(lh_file_in);
        [vrh, frh] = read_surf(rh_file_in);
        bndL = struct('pos', double(vlh), 'tri', double(flh)+1, 'unit','mm');
        bndR = struct('pos', double(vrh), 'tri', double(frh)+1, 'unit','mm');
    end
    if ~isfield(bndL,'unit'), bndL.unit = 'mm'; end
    if ~isfield(bndR,'unit'), bndR.unit = 'mm'; end
    if min(bndL.tri(:))==0, bndL.tri = bndL.tri + 1; end
    if min(bndR.tri(:))==0, bndR.tri = bndR.tri + 1; end
end

end
