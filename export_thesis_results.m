function export_thesis_results(out)
% Assemble existing synthetic and measured results for \input in the thesis.
% Run compare_radius_profiles, compare_radius_starts, and fermentation_report([],out) first.
repo=fileparts(mfilename('fullpath'));
if nargin<1, out=fullfile(repo,'results_figures','fermentation'); end
source=fullfile(repo,'results_figures');
for name={'radius_profiles.pdf','radius_profiles.csv','radius_start_comparison.csv'}
    copyfile(fullfile(source,name{1}),fullfile(out,name{1}));
end
write_fermentation_tex(out);
s=readtable(fullfile(out,'radius_start_comparison.csv'));
fid=fopen(fullfile(out,'synthetic_results.tex'),'w'); assert(fid>=0);
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n','\begin{figure}[htbp]','\centering', ...
    '\includegraphics[width=0.9\linewidth]{figs/fermentation/radius_profiles.pdf}', ...
    '\caption{Radius profile likelihoods for synthetic spectra generated at median radii of 1 and 7~$\mu$m with the same noise realization. The horizontal line marks the approximate 95\% cutoff.}', ...
    '\label{fig:report-synthetic-profiles}','\end{figure}', ...
    '\begin{table}[htbp]','\centering', ...
    '\caption{Radius recovery for one synthetic spectrum with a true median radius of 7~$\mu$m. Intervals summarize retained samples within each individual chain.}', ...
    '\label{tab:report-synthetic-starts}','\begin{tabular}{rrrr}','\hline', ...
    'Start ($\mu$m) & Median ($\mu$m) & Central 95\% ($\mu$m) & RMSE \\','\hline');
for j=1:height(s)
    fprintf(fid,'%.0f & %.2f & %.2f--%.2f & %.3f %s\n',s.start_um(j), ...
        s.median_um(j),s.q025_um(j),s.q975_um(j),s.RMSE(j),'\\');
end
fprintf(fid,'%s\n','\hline','\end{tabular}','\end{table}');
end