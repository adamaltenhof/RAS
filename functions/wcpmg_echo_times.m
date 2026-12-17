function t = wcpmg_echo_times(acq, nechoes)
%WCPMG_ECHO_TIMES  Echo-top times (s) for the WCPMG / WCPMG-IR pulse programs.
%
%   t = wcpmg_echo_times(read_acqus('Exp_2D/100'))        % all L22 echoes
%   t = wcpmg_echo_times(read_acqus('Exp_2D/100'), 87)    % first 87 echoes
%
%   From the pulse program (wcpmg_IR.ara):
%       (p11) excitation, echod = d6/2 - p11/2 + d3, 1u,
%       loop L22 times: (p11) refocusing, d3, 1u, d6 (acquire), 1u, d3
%   Excitation centre to first refocusing centre:
%       tau = p11/2 + echod + 1u + p11/2 = p11 + d6/2 - p11/2 + d3 + 1u
%   Echo period (one loop) = p11 + 2*d3 + d6 + 2u = 2*tau.
%   Echo n peaks in the middle of its d6 window, at n * period from the
%   excitation centre.
%
%   Times are a column vector in seconds.

p11 = acq.P(12);           % Bruker P11
d3  = acq.D(4);            % Bruker D3
d6  = acq.D(7);            % Bruker D6
l22 = acq.L(23);           % Bruker L22
if nargin < 2 || isempty(nechoes)
    nechoes = l22;
elseif nechoes > l22
    error('wcpmg_echo_times:n', 'Asked for %d echoes but L22 = %d.', nechoes, l22);
end
period = p11 + 2*d3 + d6 + 2e-6;
t = (1:nechoes)' * period;
end
