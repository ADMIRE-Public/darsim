function p = gcp(varargin) %#ok<INUSD>
%GCP  Stand-in used by DARSim Studio when the Parallel Computing Toolbox is
%     not installed. DARSim only calls gcp('nocreate') to ask whether a
%     parallel pool is open. Without the toolbox there is none, so this
%     returns [] and DARSim uses its normal serial solver (A\b).
%     DARSim Studio adds this folder to the MATLAB path only when the
%     toolbox is missing, so it never hides the real gcp.
p = [];
end
