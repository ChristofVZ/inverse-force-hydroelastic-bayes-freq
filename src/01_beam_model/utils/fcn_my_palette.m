function P = fcn_my_palette()
% myPalette  Central place to store your colors.
% Returns:
%   P.hex : string array of hex colors
%   P.rgb : Nx3 double in [0,1]
%   P.map : struct with named colors (rgb)

P.map.black  = hex2rgb("#151F30");
P.map.red    = hex2rgb("#E3371E");
P.map.yellow = hex2rgb("#FFAE00");
P.map.brown  = hex2rgb("#502000");
P.map.pink   = hex2rgb("#FF5F5D");
P.map.blue   = hex2rgb("#0099DD");

% Default order (change anytime)
P.hex = ["#151F30"; "#E3371E"; "#FFAE00"; "#502000"; "#FF5F5D"; "#0099DD"];
P.rgb = hex2rgb(P.hex);
end

