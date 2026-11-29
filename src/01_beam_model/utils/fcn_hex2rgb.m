function rgb = fcn_hex2rgb(hex)
% Accepts "#RRGGBB" string(s) or char(s)
hex = string(hex);
hex = erase(hex,"#");
rgb = zeros(numel(hex),3);
for i = 1:numel(hex)
    v = sscanf(hex(i), '%2x%2x%2x', [1 3]);
    rgb(i,:) = double(v)/255;
end
end
