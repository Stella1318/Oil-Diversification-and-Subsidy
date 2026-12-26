% subsidypolicy24.mod -- Trade War Strategy / EF8902 Part 2
% Author: Stella Abelinde
% Regenerated 2026-11-24 to reproduce the current quantitative report.
% Subsidy policy: same tariff and diversion plus 50% cost reimbursement.
%
% RUN: dynare subsidypolicy24.mod
% Standalone: no external steady-state or results-export helper is required.
% The optional overlay_three_models24.m runs all three files and compares them.
%
% EXPERIMENT
% 150 MODEL periods, perfect foresight. Tariff and diversion are explicitly
% zero in periods 1-9 and activate at period 10. The terminal endval keeps the
% intervention permanent after period 150; 150 is the display/solution horizon.
% Anticipatory movements before period 10 are possible in endogenous variables.
%
% CAPITAL AND UNITS
% k is log END-OF-PERIOD capital; exp(k(-1)) produces output at time t.
% I_t = exp(k_t) - (1-delta1)*exp(k_(t-1)). Do not add predetermined_variables k.
% c1,c2,k,y,w,r,xD,mD,p1,p2,pw1 are LOGS; premium,dcost,gsub,tax are LEVELS.
% a and L are logs of productivity and fixed labor. tm and q are level rates.
% Figures show exact percentage deviations from the PRE-TARIFF steady state.
%
% CALIBRATION (2024 reference; calendar frequency remains provisional)
% beta1=.987; alpha1=.3517; delta1=.0533; gamma1=.50; etaX=.23.
% etaX is an Alberta heavy-oil demand-elasticity proxy applied to this model.
% oilShareUS=140.8/780.8: US-bound crude receipts / all Canadian goods exports.
% qtarget=1.3/4.1: 1.3 mb/d redirected from the project's 4.1 mb/d benchmark.
% rowRecovery=1.05 means 105% GROSS receipts, not 1.05 percent.
% The 1.05 calibration is informed by TMX data and the University of Alberta
% China Institute, as stated in the latest report. It is a calibrated price
% ratio, not a directly estimated structural parameter. Logistics are separate.
% priceOilUSD=65.30; costUSD=8 average incremental US$/barrel at qtarget.
% kappa=2*costUSD/(qtarget*priceOilUSD); cost sensitivities are US$6 and US$12.
% subsidyRate=0.5; government reimbursement is financed by lump-sum tax.
%
% MODEL SCOPE (unchanged from the quantitative report)
% Two-good aggregate model without international borrowing or lending.
% Good 1 has an oil-scaled export-receipts adjustment; there is no separately
% cleared physical oil sector or endogenous infrastructure stock in this code.
% Diversion is imposed. The financed subsidy reallocates costs between firms
% and taxpayers; it does not lower real delivery costs. Thus the two policy
% cases have the same aggregate real paths under the retained assumptions.
% Segmented elasticities and deterrence are not endogenous in this simulation.
%
% Sources retained from the report:
% CER 2024 crude-oil annual trade summary and Canada-US energy-trade overview;
% Schaufele & Winter (2023), Energies 16(3), 1389;
% TMX / University of Alberta China Institute (2025), gross-price calibration.
% Dynare timing documentation: https://www.dynare.org/manual/the-model-file.html

var c1 c2 k y w r xD mD p1 p2 pw1 premium dcost gsub tax;
varexo a L tm q;
parameters beta1 alpha1 delta1 gamma1 etaX Xbar PW1bar PW2;
parameters oilShareUS qtarget rowRecovery priceOilUSD costUSD kappa subsidyRate;

beta1=0.987;
alpha1=0.3517;
delta1=0.0533;
gamma1=0.50;
etaX=0.23;
PW1bar=1;
PW2=log(1);
priceOilUSD=65.30;
costUSD=8;
oilShareUS=140.8/780.8;
qtarget=1.3/4.1;
rowRecovery=1.05;
kappa=2*costUSD/(qtarget*priceOilUSD);
subsidyRate=0.5;

% Xbar is model-implied reference aggregate exports, NOT physical barrels.
Rk=1/beta1-1+delta1;
Kbar=(alpha1*PW1bar/Rk)^(1/(1-alpha1));
Ybar=Kbar^alpha1;
C1bar=gamma1*(Ybar-delta1*Kbar/PW1bar);
Xbar=Ybar-C1bar;
assert(Xbar>0 && C1bar>0 && kappa>0,'Invalid baseline calibration');

model;
   exp(c2)=((1-gamma1)/gamma1)*exp(p1)*exp(c1)/exp(p2);
   exp(c1(+1))/(beta1*exp(c1))*exp(p1(+1))/exp(p1)=exp(p2(+1))/exp(p2)*(exp(r(+1))/exp(p2(+1))+1-delta1);
   exp(w)=(1-alpha1)*exp(p1)*exp(a)*exp(k(-1))^(alpha1)*exp(L)^(-alpha1);
   exp(r)=alpha1*exp(p1)*exp(a)*exp(k(-1))^(alpha1-1)*exp(L)^(1-alpha1);
   exp(y)=exp(a)*exp(k(-1))^(alpha1)*(exp(L))^(1-alpha1);
   exp(c1)+exp(xD)=exp(y);
   exp(c2)+exp(k)-(1-delta1)*exp(k(-1))=exp(mD);
   exp(p1)*exp(xD)+premium-dcost+gsub-tax=exp(p2)*exp(mD);
   % Tariff wedge: domestic producer price = export price / (1+tariff).
   exp(p1)=exp(pw1)/(1+tm);
   exp(p2)=exp(PW2);
   % Foreign demand: X = Xbar * (PW1/PW1bar)^(-etaX).
   % pw1 is the endogenous foreign-buyer price; 15 variables and equations.
   exp(xD)=Xbar*(exp(pw1)/PW1bar)^(-etaX);
   % Extra gross revenue from redirected oil vs US producer receipt,
   % with gross ROW price = 105% of pre-tariff reference price.
   premium=Xbar*oilShareUS*q*(rowRecovery*PW1bar-exp(p1));
   % Quadratic incremental logistics resource cost, in Good 2 units.
   dcost=Xbar*oilShareUS*(kappa/2)*q^2;
   % Explicit fiscal transfer, paid to exporters, financed by lump-sum tax.
   gsub=subsidyRate*dcost;
   tax=gsub;
end;

initval;
 a=log(1);
 L=log(1);
 tm=0;
 q=0;
 pw1=log(PW1bar);
 p2=PW2;
 p1=log(PW1bar);
 r=log((1/beta1-1+delta1)*exp(p2));
 k=log((exp(r)/(alpha1*exp(p1)*exp(a)))^(1/(alpha1-1))*exp(L));
 y=log(exp(a)*exp(k)^alpha1*exp(L)^(1-alpha1));
 w=log(exp(p1)*(1-alpha1)*exp(a)*exp(k)^alpha1*exp(L)^(-alpha1));
 c1=log(gamma1*(exp(y)-(exp(p2)/exp(p1))*delta1*exp(k)));
 c2=log((1-gamma1)*exp(p1)*exp(c1)/(gamma1*exp(p2)));
 xD=log(exp(y)-exp(c1));
 mD=log(exp(c2)+delta1*exp(k));
 premium=0;
 dcost=0;
 gsub=0;
 tax=0;
end;
steady(tolf=1e-12);
check;
initial_steady_state = oo_.steady_state;
initial_exogenous = oo_.exo_steady_state;

% Permanent terminal regime (not a tariff ending in period 150).
endval;
 tm=0.10;
 q=qtarget;
end;
steady(tolf=1e-12);
check;

% Shock periods use actual LEVELS of exogenous tm and q, not increments.
shocks;
 var tm;
 periods 1:9, 10:150;
 values 0, 0.10;
 var q;
 periods 1:9, 10:150;
 values 0, (qtarget);
end;

perfect_foresight_setup(periods=150);

% Verify the actual exogenous matrix BEFORE solving, including early dates.
verbatim;
tw24_setup_cols = M_.maximum_lag + (1:options_.periods);
tw24_setup_exonames = cellstr(M_.exo_names);
tw24_setup_tau = oo_.exo_simul(tw24_setup_cols,strcmp(tw24_setup_exonames,'tm'));
tw24_setup_q = oo_.exo_simul(tw24_setup_cols,strcmp(tw24_setup_exonames,'q'));
tw24_setup_qfinal = oo_.exo_steady_state(strcmp(tw24_setup_exonames,'q'));
assert(options_.periods>=10,'Simulation horizon must include period 10.');
assert(max(abs(tw24_setup_tau(1:9)))<1e-12 && max(abs(tw24_setup_q(1:9)))<1e-12,...
    'Tariff/diversion must be zero in periods 1-9.');
assert(max(abs(tw24_setup_tau(10:end)-0.10))<1e-12,...
    'Tariff must be 10 percent from period 10 onward.');
assert(max(abs(tw24_setup_q(10:end)-tw24_setup_qfinal))<1e-12,...
    'Diversion path differs from the terminal policy target.');
end;

perfect_foresight_solver(tolf=1e-10, maxit=1000);

% Self-contained results export. No external helper .m file is required.
verbatim;
R = struct();
R.package_version = '2026-11-24-report-match';
R.model = M_.fname;
R.created = datestr(now,31);
R.dynare_version = dynare_version();
R.runtime_version = version();
R.periods = options_.periods;
R.period = (1:R.periods)';
R.endo_names = cellstr(M_.endo_names);
R.exo_names = cellstr(M_.exo_names);
R.param_names = cellstr(M_.param_names);
R.params = M_.params(:);
R.initial_ss_raw = initial_steady_state(:);
R.terminal_ss_raw = oo_.steady_state(:);
R.initial_exogenous = initial_exogenous(:);
R.terminal_exogenous = oo_.exo_steady_state(:);
R.endo_simul_raw = oo_.endo_simul;
R.exo_simul_raw = oo_.exo_simul;
R.maximum_lag = M_.maximum_lag;
R.maximum_lead = M_.maximum_lead;
R.solver_status = oo_.deterministic_simulation.status;
assert(R.solver_status == 1,'Perfect-foresight solver did not converge.');

tw24_idx = @(name) find(strcmp(R.endo_names,name),1);
tw24_ix = @(name) find(strcmp(R.exo_names,name),1);
tw24_ip = @(name) find(strcmp(R.param_names,name),1);
tw24_cols = M_.maximum_lag + (1:R.periods);
R.endo_raw = oo_.endo_simul(:,tw24_cols);
R.exogenous = oo_.exo_simul(tw24_cols,:);
R.levels = R.endo_raw;
R.initial_ss_levels = R.initial_ss_raw;
R.terminal_ss_levels = R.terminal_ss_raw;
R.level_pct = NaN(size(R.levels));
tw24_log_names = {'c1','c2','k','y','w','r','xD','mD','p1','p2','pw1'};
for tw24_j = 1:numel(tw24_log_names)
    tw24_z = tw24_idx(tw24_log_names{tw24_j});
    R.levels(tw24_z,:) = exp(R.endo_raw(tw24_z,:));
    R.initial_ss_levels(tw24_z) = exp(R.initial_ss_raw(tw24_z));
    R.terminal_ss_levels(tw24_z) = exp(R.terminal_ss_raw(tw24_z));
    R.level_pct(tw24_z,:) = 100*(R.levels(tw24_z,:)/R.initial_ss_levels(tw24_z)-1);
end
% premium, dcost, gsub and tax are LEVEL variables and must not be exponentiated.
% Their initial levels are zero, so percentage deviations are undefined (NaN).
assert(all(isfinite(R.levels(:))),'Non-finite simulation result.');
assert(all(isfinite(R.initial_ss_levels)) && all(isfinite(R.terminal_ss_levels)),...
    'Non-finite steady state.');

R.max_pre10_tariff = max(abs(R.exogenous(1:9,tw24_ix('tm'))));
R.max_pre10_diversion = max(abs(R.exogenous(1:9,tw24_ix('q'))));
R.max_pre10_subsidy = max(abs(R.levels(tw24_idx('gsub'),1:9)));
R.max_post10_tariff_error = max(abs(R.exogenous(10:end,tw24_ix('tm'))-0.10));
R.max_post10_diversion_error = max(abs(R.exogenous(10:end,tw24_ix('q'))-R.terminal_exogenous(tw24_ix('q'))));
R.max_fiscal_imbalance = max(abs(R.levels(tw24_idx('gsub'),:)-R.levels(tw24_idx('tax'),:)));
assert(max([R.max_pre10_tariff R.max_pre10_diversion R.max_pre10_subsidy ...
    R.max_post10_tariff_error R.max_post10_diversion_error R.max_fiscal_imbalance]) < 1e-9,...
    'Timing or fiscal accounting check failed.');

tw24_beta = R.params(tw24_ip('beta1'));
tw24_alpha = R.params(tw24_ip('alpha1'));
tw24_delta = R.params(tw24_ip('delta1'));
tw24_gamma = R.params(tw24_ip('gamma1'));
tw24_eta = R.params(tw24_ip('etaX'));
tw24_X0 = R.params(tw24_ip('Xbar'));
tw24_P0 = R.params(tw24_ip('PW1bar'));
tw24_s = R.params(tw24_ip('oilShareUS'));
tw24_theta = R.params(tw24_ip('rowRecovery'));
tw24_kappa = R.params(tw24_ip('kappa'));
tw24_sigma = R.params(tw24_ip('subsidyRate'));
tw24_v = @(name) R.levels(tw24_idx(name),:);
tw24_next = @(name) exp(oo_.endo_simul(tw24_idx(name),tw24_cols+1));
tw24_Klag = exp(oo_.endo_simul(tw24_idx('k'),tw24_cols-1));
tw24_A = exp(R.exogenous(:,tw24_ix('a')))';
tw24_L = exp(R.exogenous(:,tw24_ix('L')))';
tw24_tau = R.exogenous(:,tw24_ix('tm'))';
tw24_q = R.exogenous(:,tw24_ix('q'))';

R.investment = tw24_v('k')-(1-tw24_delta)*tw24_Klag;
R.consumption_index = tw24_v('c1').^tw24_gamma .* tw24_v('c2').^(1-tw24_gamma);
R.initial_investment = tw24_delta*R.initial_ss_levels(tw24_idx('k'));
R.terminal_investment = tw24_delta*R.terminal_ss_levels(tw24_idx('k'));
R.initial_consumption_index = R.initial_ss_levels(tw24_idx('c1'))^tw24_gamma * R.initial_ss_levels(tw24_idx('c2'))^(1-tw24_gamma);
R.terminal_consumption_index = R.terminal_ss_levels(tw24_idx('c1'))^tw24_gamma * R.terminal_ss_levels(tw24_idx('c2'))^(1-tw24_gamma);
R.private_logistics_cost = tw24_v('dcost')-tw24_v('gsub');
R.investment_pct = 100*(R.investment/R.initial_investment-1);
R.consumption_index_pct = 100*(R.consumption_index/R.initial_consumption_index-1);

% Direct evaluation of the 15 equilibrium equations, independent of the
% generated-function API, to remain portable across Dynare versions.
R.dynamic_residual = zeros(15,R.periods);
R.dynamic_residual(1,:) = tw24_v('c2')-((1-tw24_gamma)/tw24_gamma).*tw24_v('p1').*tw24_v('c1')./tw24_v('p2');
R.dynamic_residual(2,:) = tw24_next('c1')./(tw24_beta*tw24_v('c1')).*tw24_next('p1')./tw24_v('p1') ...
    -tw24_next('p2')./tw24_v('p2').*(tw24_next('r')./tw24_next('p2')+1-tw24_delta);
R.dynamic_residual(3,:) = tw24_v('w')-(1-tw24_alpha).*tw24_v('p1').*tw24_A.*tw24_Klag.^tw24_alpha.*tw24_L.^(-tw24_alpha);
R.dynamic_residual(4,:) = tw24_v('r')-tw24_alpha.*tw24_v('p1').*tw24_A.*tw24_Klag.^(tw24_alpha-1).*tw24_L.^(1-tw24_alpha);
R.dynamic_residual(5,:) = tw24_v('y')-tw24_A.*tw24_Klag.^tw24_alpha.*tw24_L.^(1-tw24_alpha);
R.dynamic_residual(6,:) = tw24_v('c1')+tw24_v('xD')-tw24_v('y');
R.dynamic_residual(7,:) = tw24_v('c2')+R.investment-tw24_v('mD');
R.dynamic_residual(8,:) = tw24_v('p1').*tw24_v('xD')+tw24_v('premium')-tw24_v('dcost')+tw24_v('gsub')-tw24_v('tax')-tw24_v('p2').*tw24_v('mD');
R.dynamic_residual(9,:) = tw24_v('p1')-tw24_v('pw1')./(1+tw24_tau);
R.dynamic_residual(10,:) = tw24_v('p2')-exp(R.params(tw24_ip('PW2')));
R.dynamic_residual(11,:) = tw24_v('xD')-tw24_X0*(tw24_v('pw1')/tw24_P0).^(-tw24_eta);
R.dynamic_residual(12,:) = tw24_v('premium')-tw24_X0*tw24_s*tw24_q.*(tw24_theta*tw24_P0-tw24_v('p1'));
R.dynamic_residual(13,:) = tw24_v('dcost')-tw24_X0*tw24_s*(tw24_kappa/2)*tw24_q.^2;
R.dynamic_residual(14,:) = tw24_v('gsub')-tw24_sigma*tw24_v('dcost');
R.dynamic_residual(15,:) = tw24_v('tax')-tw24_v('gsub');
R.max_dynamic_residual = max(abs(R.dynamic_residual(:)));
assert(R.max_dynamic_residual < 1e-8,'Equilibrium residual exceeds tolerance.');
R.max_terminal_log_level_distance = max(abs(R.endo_raw(1:11,end)-R.terminal_ss_raw(1:11)));

% Embedded steady-state checks refer to the CURRENT report calibration.
% If you intentionally change parameters, the comparison is skipped.
tw24_ref_params = [0.98699999999999999; 0.35170000000000001; 0.0533; 0.5; 0.23000000000000001; 1.5826263248074364; 1; 0; 0.18032786885245911; 0.31707317073170738; 1.05; 65.299999999999997; 8; 0.77276475438803149; 0.5];
tw24_ref_initial = [0.88634851692350125; 0.88634851692350125; 13.06337350626521; 2.4689748417309381; 1.6006363898941671; 0.066471225937183437; 1.5826263248074368; 1.5826263248074368; 1; 1; 1; 0; 0; 0; 0];
tw24_ref_terminal = [0.87002013346333229; 0.8442734815190025; 12.471873760182657; 2.4290652502356744; 1.5281607757095381; 0.066471225937183437; 1.5590451167723431; 1.5090243529367402; 0.97040683203291078; 1; 1.0674475152362721; 0.0072023881386011988; 0.01108606796533888; 0.0055430339826694399; 0.0055430339826694399];
R.report_reference_applies = numel(R.params)==numel(tw24_ref_params) ...
    && max(abs(R.params-tw24_ref_params))<1e-12;
R.report_initial_error = NaN;
R.report_terminal_error = NaN;
R.report_path_error = NaN;
if R.report_reference_applies
    R.report_initial_error = max(abs(R.initial_ss_levels-tw24_ref_initial));
    R.report_terminal_error = max(abs(R.terminal_ss_levels-tw24_ref_terminal));
    assert(max([R.report_initial_error R.report_terminal_error])<1e-7,...
        'Steady states do not match the quantitative report.');
    tw24_ref_file = fullfile(pwd,'report_reference24.mat');
    if exist(tw24_ref_file,'file') == 2
        tw24_ref_load = load(tw24_ref_file,'reference24');
        assert(isfield(tw24_ref_load,'reference24') && isfield(tw24_ref_load.reference24,R.model),...
            'Reference file is missing this scenario.');
        tw24_ref = tw24_ref_load.reference24.(R.model);
        assert(isequal(R.endo_names(:),tw24_ref.endo_names(:)),...
            'Reference variable names do not match.');
        if isequal(size(R.levels),size(tw24_ref.levels))
            R.report_path_error = max(abs(R.levels(:)-tw24_ref.levels(:)));
            assert(R.report_path_error<1e-7,'Transition paths do not match the quantitative report.');
        end
    end
else
    fprintf('\nCalibration differs from the report; report-reference comparison skipped.\n');
end

tw24_outdir = fullfile(pwd,'results24');
if ~exist(tw24_outdir,'dir')
    mkdir(tw24_outdir);
end
save(fullfile(tw24_outdir,[R.model '_results.mat']),'R','-v7');

% Transition CSV: all variables in levels; a and L are logarithmic exogenous
% inputs (zero means A=1 and labor=1). tm and q are rates in levels.
tw24_headers = [{'period'}; R.endo_names(:); {'investment';'consumption_index';'private_logistics_cost'}; R.exo_names(:)];
tw24_data = [R.period R.levels' R.investment' R.consumption_index' R.private_logistics_cost' R.exogenous];
tw24_fid = fopen(fullfile(tw24_outdir,[R.model '_transition_levels.csv']),'w');
assert(tw24_fid>=0,'Cannot write transition CSV.');
fprintf(tw24_fid,'%s',tw24_headers{1});
for tw24_j=2:numel(tw24_headers)
    fprintf(tw24_fid,',%s',tw24_headers{tw24_j});
end
fprintf(tw24_fid,'\n');
for tw24_t=1:size(tw24_data,1)
    fprintf(tw24_fid,'%.15g',tw24_data(tw24_t,1));
    fprintf(tw24_fid,',%.15g',tw24_data(tw24_t,2:end));
    fprintf(tw24_fid,'\n');
end
fclose(tw24_fid);

tw24_log_idx = cellfun(tw24_idx,tw24_log_names);
tw24_pct_headers = [{'period'} tw24_log_names {'investment','consumption_index'}];
tw24_pct_data = [R.period R.level_pct(tw24_log_idx,:)' R.investment_pct' R.consumption_index_pct'];
tw24_fid = fopen(fullfile(tw24_outdir,[R.model '_transition_pct.csv']),'w');
assert(tw24_fid>=0,'Cannot write percentage CSV.');
fprintf(tw24_fid,'%s',tw24_pct_headers{1});
for tw24_j=2:numel(tw24_pct_headers)
    fprintf(tw24_fid,',%s',tw24_pct_headers{tw24_j});
end
fprintf(tw24_fid,'\n');
for tw24_t=1:size(tw24_pct_data,1)
    fprintf(tw24_fid,'%.15g',tw24_pct_data(tw24_t,1));
    fprintf(tw24_fid,',%.15g',tw24_pct_data(tw24_t,2:end));
    fprintf(tw24_fid,'\n');
end
fclose(tw24_fid);

tw24_stat_names = [R.endo_names(:); {'investment';'consumption_index'}];
tw24_stat_initial = [R.initial_ss_levels; R.initial_investment; R.initial_consumption_index];
tw24_stat_terminal = [R.terminal_ss_levels; R.terminal_investment; R.terminal_consumption_index];
tw24_fid = fopen(fullfile(tw24_outdir,[R.model '_steady_states.csv']),'w');
assert(tw24_fid>=0,'Cannot write steady-state CSV.');
fprintf(tw24_fid,'variable,initial_level,terminal_level,terminal_percent_change\n');
fprintf('\n%s: steady states in LEVELS (not raw logs)\n',R.model);
fprintf('%-20s %15s %15s %15s\n','Variable','Pre-tariff','Long run','Change (%)');
for tw24_j=1:numel(tw24_stat_names)
    tw24_pct = NaN;
    if tw24_stat_initial(tw24_j)>0
        tw24_pct = 100*(tw24_stat_terminal(tw24_j)/tw24_stat_initial(tw24_j)-1);
    end
    fprintf(tw24_fid,'%s,%.15g,%.15g,%.15g\n',tw24_stat_names{tw24_j},tw24_stat_initial(tw24_j),tw24_stat_terminal(tw24_j),tw24_pct);
    fprintf('%-20s %15.8f %15.8f %15.6f\n',tw24_stat_names{tw24_j},tw24_stat_initial(tw24_j),tw24_stat_terminal(tw24_j),tw24_pct);
end
fclose(tw24_fid);
fprintf('\nCHECKS PASSED: solver, period-10 timing, fiscal budget, equilibrium residuals.\n');
fprintf('Maximum equilibrium residual: %.3e\n',R.max_dynamic_residual);
if R.report_reference_applies
    fprintf('Report initial/terminal SS errors: %.3e / %.3e\n',R.report_initial_error,R.report_terminal_error);
    if isfinite(R.report_path_error)
        fprintf('Report full-path maximum level difference: %.3e\n',R.report_path_error);
    end
end
fprintf('MAT and CSV outputs: %s\n',tw24_outdir);

% Individual-model plot; suppressed by dynare ... nograph (used by overlay).
% Plot errors do not discard a successfully solved and saved simulation.
tw24_show_graph = ~isfield(options_,'nograph') || ~options_.nograph;
if tw24_show_graph
    try
        tw24_titles = {'Output','End-of-period capital','Investment','Good 1 consumption','Good 2 consumption','Wage in Good 2 units'};
        tw24_macro = [R.level_pct(tw24_idx('y'),:); R.level_pct(tw24_idx('k'),:); R.investment_pct; ...
            R.level_pct(tw24_idx('c1'),:); R.level_pct(tw24_idx('c2'),:); R.level_pct(tw24_idx('w'),:)];
        tw24_screen = get(0,'ScreenSize');
        tw24_width = min(1100,max(600,0.85*tw24_screen(3)));
        tw24_height = min(740,max(400,0.80*tw24_screen(4)));
        tw24_fig = figure('Name',[R.model ': percent changes from pre-tariff steady state'],...
            'NumberTitle','off','WindowStyle','normal','Color','w','Units','pixels',...
            'Position',[40 40 tw24_width tw24_height]);
        for tw24_j=1:6
            subplot(3,2,tw24_j);
            plot(R.period,tw24_macro(tw24_j,:),'Color',[0.08 0.28 0.50],'LineWidth',1.8);
            hold on;
            tw24_ylim = ylim;
            plot([10 10],tw24_ylim,'k:','HandleVisibility','off');
            ylim(tw24_ylim);
            xlim([1 R.periods]);
            grid on;
            title(tw24_titles{tw24_j});
            xlabel('Model period');
            ylabel('% from pre-tariff steady state');
            set(gca,'FontSize',10,'Box','off');
        end
        set(tw24_fig,'PaperUnits','inches','PaperPosition',[0 0 tw24_width/100 tw24_height/100],...
            'PaperSize',[tw24_width/100 tw24_height/100]);
        drawnow;
        print(tw24_fig,fullfile(tw24_outdir,[R.model '_macro.png']),'-dpng','-r160');
        print(tw24_fig,fullfile(tw24_outdir,[R.model '_macro.pdf']),'-dpdf');
        savefig(tw24_fig,fullfile(tw24_outdir,[R.model '_macro.fig']));
    catch tw24_plot_error
        warning('Simulation saved; figure export failed: %s',tw24_plot_error.message);
    end
end
end;
