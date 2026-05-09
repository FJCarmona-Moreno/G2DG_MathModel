function patients = load_data(Dataset)
%LOAD_DATA  Loads and structures patient data from Dataset.
%   patients = load_data(filename)
%   Returns a struct array with one element per patient.
%
%   Each struct contains:
%       ID               - Patient identifier (string)
%       Source           - Data source / study name
%       Treatment        - Treatment type
%       Treatment_Start  - Treatment start time (days)
%       Treatment_End    - Treatment end time (days)
%       n_obs            - Number of MRI observations
%       ObsNumber        - Observation index vector [n x 1]
%       Time_days        - Observation times in days [n x 1]
%       Vol_cm3          - Tumor volume in cm³ [n x 1]

%% 1.1 — Read file
opts = detectImportOptions(Dataset);
opts.VariableNamingRule = 'preserve';   % keep original column names as-is
T = readtable(Dataset, opts);

%% 1.2 — Extract unique patient IDs (preserving original order)
[uniqueIDs, ~, idxID] = unique(T.ID, 'stable');
nPatients = numel(uniqueIDs);
fprintf('Patients loaded: %d\n', nPatients);

%% 1.3 — Build patient struct array
patients = struct();    % initialize empty; grows dynamically in loop

for i = 1:nPatients
    rows     = idxID == i;      % logical mask for rows belonging to patient i
    firstRow = find(rows, 1);   % index of first row (for scalar metadata fields)

    % --- Identifiers and metadata (same value across all rows for a patient) ---
    patients(i).ID               = uniqueIDs{i};
    patients(i).Source           = T.Source{firstRow};
    patients(i).Treatment        = T.Treatment{firstRow};
    patients(i).Treatment_Start  = T.Treatment_Start(firstRow);  % days
    patients(i).Treatment_End    = T.Treatment_End(firstRow);    % days
    patients(i).Num_Cycles    = T.Num_Cycles(firstRow);    

    % --- Observations sorted by observation number ---
    subT = sortrows(T(rows, :), 'Observation_Number');
    patients(i).n_obs     = height(subT);
    patients(i).ObsNumber = subT.Observation_Number;  % [n x 1]
    patients(i).Time_days = subT.Time_days;           % [n x 1]
    patients(i).Vol_cm3   = subT.Vol_cm3;             % [n x 1]
end

end