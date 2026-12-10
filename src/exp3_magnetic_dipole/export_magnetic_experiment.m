function export_magnetic_experiment(paths,case_id,report)
%EXPORT_MAGNETIC_EXPERIMENT 保存原始结果、数值表和 MATLAB 图窗。

save(fullfile(paths.tables,['magnetic_diagnostics_',case_id,'.mat']),'report');
writetable(report.scan,fullfile(paths.tables,['ill_conditioning_',case_id,'.csv']));
spectra = array2table(report.normalized_spectrum);
spectra.Properties.VariableNames = cellstr(compose('sigma_norm_%02d',1:width(spectra)));
spectra = addvars(spectra,report.scan.dipole_count,'Before',1,'NewVariableNames','dipole_count');
writetable(spectra,fullfile(paths.tables,['singular_values_',case_id,'.csv']));

curve = report.noisy_fits.tikhonov.iter_history.l_curve;
curve_selected = false(numel(curve.lambda),1);
curve_selected(curve.selected) = true;
l_curve = table(curve.lambda(:),curve.residual_norm(:),curve.solution_norm(:), ...
    curve.curvature(:),curve_selected,'VariableNames', ...
    {'lambda','residual_norm_T','moment_norm_Am2','curvature','selected'});
writetable(l_curve,fullfile(paths.tables,['l_curve_',case_id,'.csv']));

p = report.fits.mopso.iter_history;
pareto_selected = false(size(p.pareto_objectives,1),1);
pareto_selected(p.selected_pareto_index) = true;
pareto = table(p.pareto_objectives(:,1),p.pareto_objectives(:,2), ...
    cellfun(@numel,p.pareto_locations_m),pareto_selected, ...
    'VariableNames',{'train_RE','log10_cond','dipole_count','selected'});
writetable(pareto,fullfile(paths.tables,['pareto_',case_id,'.csv']));

fig = figure('Visible','off','Color','w');
cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
ax = axes(fig,'FontSize',11);
counts = [3,7,13,19,25];
for count = counts
    row = find(report.scan.dipole_count == count);
    s = report.normalized_spectrum(row,:);
    semilogy(ax,1:nnz(isfinite(s)),s(isfinite(s)),'o-', ...
        'MarkerSize',3,'DisplayName',sprintf('N = %d',count));
    hold(ax,'on')
end
xlabel(ax,'Singular value index');
ylabel(ax,'Normalized singular value');
legend(ax,'Location','southwest');
grid(ax,'on');
save_plot(fig,paths.figures,['singular_values_',case_id]);

reset_plot(ax)
yyaxis(ax,'left');
semilogy(ax,report.scan.dipole_count,report.scan.cond_num,'o-','MarkerSize',3);
ylabel(ax,'Condition number');
yyaxis(ax,'right');
semilogy(ax,report.scan.dipole_count,report.scan.noisy_moment_norm_Am2,'s-','MarkerSize',3);
ylabel(ax,'Noisy moment norm (A m^2)');
xlabel(ax,'Dipole count');
grid(ax,'on');
save_plot(fig,paths.figures,['conditioning_',case_id]);

delete(ax);
ax = axes(fig,'FontSize',11);
semilogy(ax,report.scan.dipole_count,report.scan.clean_validation_RE,'o-', ...
    'MarkerSize',3,'DisplayName','Clean training, held-out plane');
hold(ax,'on')
semilogy(ax,report.scan.dipole_count,report.scan.noisy_validation_RE,'s-', ...
    'MarkerSize',3,'DisplayName','Noisy training, held-out plane');
semilogy(ax,report.scan.dipole_count,report.scan.noisy_train_RE,'^-', ...
    'MarkerSize',3,'DisplayName','Noisy training residual');
semilogy(ax,report.scan.dipole_count,report.scan.tikhonov_noisy_validation_RE,'d-', ...
    'MarkerSize',3,'DisplayName','Tikhonov, noisy training, held-out plane');
xlabel(ax,'Dipole count');
ylabel(ax,'Relative L2 error (ratio)');
legend(ax,'Location','best');
grid(ax,'on');
save_plot(fig,paths.figures,['noise_sensitivity_',case_id]);

reset_plot(ax);
for count = [5,17]
    row = find(report.scan.dipole_count == count);
    centers = report.scan_dipole_centers_m{row};
    moments = report.scan_ols_dipole_moments_Am2{row};
    plot(ax,centers(:,1),moments(:,3),'o-','MarkerSize',4, ...
        'DisplayName',sprintf('N = %d',count));
    hold(ax,'on')
end
xlabel(ax,'Dipole axial position (m)');
ylabel(ax,'Vertical dipole moment (A m^2)');
title(ax,'OLS solution with noisy training data');
legend(ax,'Location','best');
grid(ax,'on');
save_plot(fig,paths.figures,['dipole_moments_',case_id]);

reset_plot(ax);
loglog(ax,l_curve.residual_norm_T,l_curve.moment_norm_Am2,'-');
hold(ax,'on')
loglog(ax,l_curve.residual_norm_T(curve_selected),l_curve.moment_norm_Am2(curve_selected), ...
    'o','LineWidth',1.2);
xlabel(ax,'Residual norm (T)');
ylabel(ax,'Moment norm (A m^2)');
title(ax,'Tikhonov L-curve with noisy training data');
grid(ax,'on');
save_plot(fig,paths.figures,['l_curve_',case_id]);

reset_plot(ax);
plot(ax,pareto.train_RE,pareto.log10_cond,'o','DisplayName','Non-dominated layouts');
hold(ax,'on')
plot(ax,pareto.train_RE(pareto_selected),pareto.log10_cond(pareto_selected), ...
    's','LineWidth',1.2,'DisplayName','Selected layout');
xlabel(ax,'Training relative L2 error (ratio)');
ylabel(ax,'log_{10}(condition number)');
legend(ax,'Location','best');
grid(ax,'on');
save_plot(fig,paths.figures,['pareto_',case_id]);
end

function reset_plot(ax)
cla(ax,'reset');
set(ax,'FontSize',11);
end

function save_plot(fig,folder,name)
exportgraphics(fig,fullfile(folder,[name,'.pdf']),'ContentType','vector');
exportgraphics(fig,fullfile(folder,[name,'.png']),'Resolution',300);
savefig(fig,fullfile(folder,[name,'.fig']));
end
