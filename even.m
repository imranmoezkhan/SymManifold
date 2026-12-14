function [e] = even(l,h)
% even - Outputs all even numbers (e) between an upper (u) and lower (l) range

e = [];
    for i = l:h
        if rem(i,2) == 0
            e = [e i];
        end
    end
end

