%% Simulation of RT and TMZ in G2DG
% This script reproduces the main results, and figures for 
% the publication: "Quantitative assessment of early and late cell death 
% induced by radiotherapy and temozolomide in grade 2 diffuse gliomas and 
% its clinical relevance"
%
% Description: 
% Loads anonymized clinical data, solves the ODE system for the 
% Radiotherapy (RT) and Temozolomide (TMZ) cohorts, and generates figures.
%
% Authors: F. J. Carmona-Moreno, A. Gallegos, Raúl A. Hernández-Estrada,
%           Miguel A. Osorio-Chávez, Luis E. Ayala-Hernández
% Date: Feb 2026
% Version: 3.2

%% 1. INITIALIZATION 
clc; clear ; close all;

addpath(genpath('./functions'))
%% 2. CLINICAL DATA AND PARAMETER LOADING
fprintf('Loading clinical cohort data...\n');

patients = load_data('data/Dataset.csv');
patients  = load_parameters('data/Param_Model.csv', patients);

%% 3. FIGURE GENERATION
fprintf('Generating figures for publication...\n');

% Output folder
output_dir = fullfile(pwd, 'figures');
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

for i = 1:numel(patients)
    [patients(i).T_sol, ...
     patients(i).Y_sol, ...
     patients(i).model_type] = solve_patient(patients(i));

    plot_patient(patients(i), ...
                 patients(i).T_sol, ...
                 patients(i).Y_sol, ...
                 output_dir);
end

%% 4. Minimum analysis RT29 and RT10
S_Q       = 0.9824;
SQ_Ins    = 0.5211;
Simu_Time = 365 * 30;

analyse_minimum(patients, Simu_Time, S_Q, SQ_Ins, output_dir);
%% 4. FINAL CLEANUP
fprintf('Execution completed successfully.\n');
