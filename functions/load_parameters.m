function patients = load_parameters(filename, patients)
%LOAD_PARAMETERS  Loads model parameters and merges them into the patient struct.
%   patients = load_parameters(filename, patients)
%
%   Reads a parameter table (one row per patient) and appends the following
%   fields to each matching entry in the patients struct:
%       rho               - Tumor growth rate
%       phi               - Treatment-related decay rate
%       survival_fraction - Fraction of cells surviving treatment
%       early_cell_death  - Early cell death coefficient

%% 2.1 — Read parameter file
opts = detectImportOptions(filename);
opts.VariableNamingRule = 'preserve';
P = readtable(filename, opts);

fprintf('Parameter rows loaded: %d\n', height(P));

%% 2.2 — Match parameters to each patient by ID
nPatients  = numel(patients);
nMatched   = 0;
nUnmatched = 0;

for i = 1:nPatients
    % Find the row in P that corresponds to this patient
    rowIdx = find(strcmp(P.ID, patients(i).ID), 1);

    if ~isempty(rowIdx)
        patients(i).rho               = P.rho(rowIdx);
        patients(i).phi               = P.phi(rowIdx);
        patients(i).survival_fraction = P.survival_fraction(rowIdx);
        patients(i).early_cell_death  = P.early_cell_death(rowIdx);
        nMatched = nMatched + 1;
    else
        % Assign NaN so downstream code can detect missing parameters
        patients(i).rho               = NaN;
        patients(i).phi               = NaN;
        patients(i).survival_fraction = NaN;
        patients(i).early_cell_death  = NaN;
        nUnmatched = nUnmatched + 1;
        warning('load_parameters: no parameters found for patient %s', patients(i).ID);
    end
end

%% 2.3 — Summary
fprintf('Parameters matched : %d\n', nMatched);
if nUnmatched > 0
    fprintf('WARNING — unmatched patients: %d (parameters set to NaN)\n', nUnmatched);
end

end