function T_treat = build_treatment_vector(patient)
%BUILD_TREATMENT_VECTOR  Generates the treatment application time vector for a patient.
%
%   T_treat = build_treatment_vector(patient)
%
%   Constructs the vector of daily treatment application times based on
%   the patient's treatment type and protocol:
%
%   Radiotherapy (RT):
%       Monday–Friday for up to 6 weeks (30 fractions max).
%       Weekly blocks of 5 consecutive days, repeated over NumCiclos fractions.
%
%   Temozolomide (TMZ):
%       12 cycles of 28 days, with 5 consecutive treatment days per cycle.
%       If NumCiclos is missing or zero, it is estimated from treatment duration.
%
%   INPUT ARGUMENTS:
%       patient - Scalar struct with fields:
%           .Treatment        - Treatment type: 'Radiotherapy' or 'Temozolomide'
%           .Treatment_Start  - Treatment start day [scalar, days from t=0]
%           .Treatment_End    - Treatment end day [scalar, days from t=0]
%           .NumCiclos        - Number of treatment cycles/fractions [scalar]
%                              (if 0 or missing for TMZ, estimated from duration)
%
%   OUTPUT ARGUMENTS:
%       T_treat - Column vector of treatment application days [Mx1, days]

%% Extract fields
StartTreatment = round(patient.Treatment_Start);
EndTreatment   = round(patient.Treatment_End);
NumCiclos      = patient.Num_Cycles;

%% Build treatment vector by protocol
switch patient.Treatment

    case 'Radiotherapy'
    % 5 days/week (Mon-Fri), 6 weeks = 30 fractions
    % Weekly offset: 0,7,14,21,28,35,42 days from start
    weekly_offset = repelem(0:7:42, 5);                    % [0,0,0,0,0,7,7,7,7,7,...]
    daily_offset  = repmat(0:4, 1, 7);                     % [0,1,2,3,4,0,1,2,3,4,...]
    aux           = weekly_offset + daily_offset + StartTreatment;
    T_treat       = aux(1:NumCiclos)';
    case 'Temozolomide'
        % 5 consecutive days every 28-day cycle, up to 12 cycles
        aux    = repelem(0:28:1372, 5) + ...
                 repmat(StartTreatment : StartTreatment+4, 1, 50);
        T_treat = aux(1 : 5*NumCiclos)';

    otherwise
        error('build_treatment_vector: unknown treatment type ''%s'' for patient %s.', ...
              patient.Treatment, patient.ID);
end

fprintf('Patient %-6s -> %-14s | Cycles: %2d\n', ...
        patient.ID, patient.Treatment, NumCiclos);
end