function simParams = defSimParams()
% This function defines the struct that contains the numerical parameters
%   Input:
%
%   Output:
%       simParams - the defined struct contains the numerical parameters 
%                   of the simulated system

simParams = struct();

simParams.totalTime = 2;

simParams.dt = 1e-2;

simParams.tol = 1e-3;

simParams.maximum_iter = 20;

simParams.Nsteps = round(simParams.totalTime/simParams.dt);

simParams.plotStep = 1;

end
