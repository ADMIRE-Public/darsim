% DARSim Studio copy of DARSim's end_of_sim_evaluator (darsim_legacy/Drivers), put ahead of DARSim on the path for runs
% started from Studio. Besides TOTAL_TIME, the run also ends (normally: the final state is written as a report step and the
% well rates are saved) when
%   - the number of time steps reaches TIMESTEPS (the original test is commented out in DARSim), or
%   - the file named by the environment variable DARSIM_STUDIO_STOP exists (Studio's Stop button creates it).
classdef end_of_sim_evaluator
    properties
        TotalTime
        MaxNumberOfTimeSteps
    end
    methods
        function obj = end_of_sim_evaluator(total_time, max_n_tsteps)
            obj.TotalTime = total_time;
            obj.MaxNumberOfTimeSteps = max_n_tsteps;
        end
        function End = HasSimulationEnded(obj, End, Summary, ProductionSystem, Time, Ndt)
            Ndt = Ndt - 1;   % time steps completed
            if Time >= obj.TotalTime
                End = 1;
            elseif ~isempty(obj.MaxNumberOfTimeSteps) && Ndt >= obj.MaxNumberOfTimeSteps
                End = 1;
                disp(['DARSim Studio: the maximum number of time steps (TIMESTEPS = ' num2str(obj.MaxNumberOfTimeSteps) ...
                      ') is reached: ending the run at ' num2str(Time/(24*3600), 4) ' days.']);
            else
                f = getenv('DARSIM_STUDIO_STOP');
                if ~isempty(f) && isfile(f)
                    End = 1;
                    disp(['DARSim Studio: stop requested: ending the run after time step ' num2str(Ndt) ...
                          ' at ' num2str(Time/(24*3600), 4) ' days.']);
                end
            end
        end
    end
end
