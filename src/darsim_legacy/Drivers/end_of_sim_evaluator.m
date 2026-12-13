% EndOfSimEvaluator
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%DARSim 2 Reservoir Simulator
%Author: Matteo Cusini
%TU Delft
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
            Ndt = Ndt - 1;
            % if Time >= obj.TotalTime || Ndt == obj.MaxNumberOfTimeSteps
            if Time >= obj.TotalTime
                End = 1;
            elseif Ndt == obj.MaxNumberOfTimeSteps
                disp("Maximum number of time steps reached.")
                End = 1;
            end
        end
    end
end

