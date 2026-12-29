function darsim_studio_run(folder, file, ncores)
% DARSim Studio: runs a simulation as DARSim(folder, file[, ncores]) does (src/DARSim.m), with one difference: after
% DARSim's startup_darsim (addpath(genpath(pwd)) puts all DARSim folders first) this folder is put ahead again, so that
% Studio's end_of_sim_evaluator is used (TIMESTEPS limit and the graceful Stop). Start it from DARSim's src folder.
startup_darsim
addpath(fileparts(mfilename('fullpath')));
if nargin > 2
    if ncores == 1
        delete(gcp('nocreate'));
    elseif ncores > 1 && isempty(gcp('nocreate'))
        myCluster = parcluster('Processes'); parpool(myCluster, ncores);
    elseif ncores > 1 && ~isempty(gcp('nocreate')) && ncores ~= gcp('nocreate').NumWorkers
        delete(gcp('nocreate'));
        myCluster = parcluster('Processes'); parpool(myCluster, ncores);
    end
end
[folder, file] = define_input_path({folder, file});
start_diary(folder);
simulation_settings = create_darsim_settings(folder, file);
simulator = create_simulator(simulation_settings);
simulator.Run();
diary off
fclose('all');
end
