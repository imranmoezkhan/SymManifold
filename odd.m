function [o] = odd(l,h)
% odd - Outputs all odd numbers (o) between an upper (u) and lower (l) range

o = [];
    for i = l:h
        if rem(i,2) == 1
            o = [o i];
        end
    end
end

