function varargout = DefaultArgs(Args, DefArgs)
% fills in default values for optional arguments
%   [a, b, c] = DefaultArgs(varargin, {defA, defB, defC})
% each output is the given argument, or the default if it is missing or empty

if numel(Args) > numel(DefArgs)
    error('more arguments (%d) than defaults (%d)', numel(Args), numel(DefArgs));
end

varargout = cell(1, max(nargout, 1));
for i = 1:max(nargout, 1)
    if i > numel(Args) || isempty(Args{i})
        varargout{i} = DefArgs{i};
    else
        varargout{i} = Args{i};
    end
end
end
