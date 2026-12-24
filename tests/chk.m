function ok = chk(name, val, ref, tol)
% CHK  Print one comparison and say whether it is within tolerance.
ok = abs(val-ref) <= tol*max(abs(ref),1e-12); tag = 'ok  '; if ~ok, tag = 'FAIL'; end
fprintf('%s %-50s %10.4f  expected %10.4f  (%+.2f%%)\n', tag, name, val, ref, 100*(val-ref)/ref);
end
