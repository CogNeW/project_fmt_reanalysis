function setup_fooof(cfg)
%SETUP_FOOOF  Connect MATLAB to the Python install that has fooof.
%   fooof runs in Python; MATLAB passes it the spectra and reads back the
%   fitted parameters, so the fits are identical to running fooof in Python.
%   Python runs out of process: in-process, numpy loads a second OpenMP
%   runtime next to MATLAB's and MATLAB aborts.

python_env = pyenv;
if python_env.Status == "NotLoaded"
    pyenv('Version', cfg.python_exe, 'ExecutionMode', 'OutOfProcess');
elseif python_env.ExecutionMode ~= "OutOfProcess"
    error('setup_fooof:inProcess', ['Python is already loaded in-process in this MATLAB session.\n' ...
        'Restart MATLAB, then run once (the setting is remembered between sessions):\n' ...
        '  pyenv(''Version'', ''%s'', ''ExecutionMode'', ''OutOfProcess'')\n' ...
        'and run again.'], cfg.python_exe);
end
addpath(cfg.fooof_mat_dir);

try
    fooof_module = py.importlib.import_module('fooof');
catch import_error
    error('setup_fooof:noFooof', ['Cannot import fooof from %s.\n' ...
        'Set cfg.python_exe in config.m to a Python with fooof 1.1 (pip install fooof==1.1.1).\n%s'], ...
        pyenv().Executable, import_error.message);
end
fprintf('Using fooof %s from %s\n', string(py.getattr(fooof_module, '__version__')), pyenv().Executable);
end
