# Written by gen/convert.jl from math/hyb/b97_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:b97_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_xc}) = 1.0e-14
_math_external(::Val{:b97_xc}) = ()
_math_defaults(::Val{:b97_xc}, ::Type{Float64}) = (; a0 = 0.1943, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.9454, 0.7471, -4.5961, 0.0, 0.0), css = (0.1737, 2.3487, -2.4868, 0.0, 0.0), cx = (0.8094, 0.5073, 0.7481, 0.0, 0.0))
_math_defaults(::Val{:b97_xc}, ::Type{Float32}) = (; a0 = 0.1943f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.9454f0, 0.7471f0, -4.5961f0, 0.0f0, 0.0f0), css = (0.1737f0, 2.3487f0, -2.4868f0, 0.0f0, 0.0f0), cx = (0.8094f0, 0.5073f0, 0.7481f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:b97_xc}, ::Type{BigFloat}) = (; a0 = big"0.1943", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.9454", big"0.7471", big"-4.5961", big"0.0", big"0.0"), css = (big"0.1737", big"2.3487", big"-2.4868", big"0.0", big"0.0"), cx = (big"0.8094", big"0.5073", big"0.7481", big"0.0", big"0.0"))
_math_file(::Val{:b97_1_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_1_xc}) = 1.0e-14
_math_external(::Val{:b97_1_xc}) = ()
_math_defaults(::Val{:b97_1_xc}, ::Type{Float64}) = (; a0 = 0.21, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.955689, 0.788552, -5.47869, 0.0, 0.0), css = (0.0820011, 2.71681, -2.87103, 0.0, 0.0), cx = (0.789518, 0.573805, 0.660975, 0.0, 0.0))
_math_defaults(::Val{:b97_1_xc}, ::Type{Float32}) = (; a0 = 0.21f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.955689f0, 0.788552f0, -5.47869f0, 0.0f0, 0.0f0), css = (0.0820011f0, 2.71681f0, -2.87103f0, 0.0f0, 0.0f0), cx = (0.789518f0, 0.573805f0, 0.660975f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:b97_1_xc}, ::Type{BigFloat}) = (; a0 = big"0.21", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.955689", big"0.788552", big"-5.47869", big"0.0", big"0.0"), css = (big"0.0820011", big"2.71681", big"-2.87103", big"0.0", big"0.0"), cx = (big"0.789518", big"0.573805", big"0.660975", big"0.0", big"0.0"))
_math_file(::Val{:b97_1p_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_1p_xc}) = 1.0e-14
_math_external(::Val{:b97_1p_xc}) = ()
_math_defaults(::Val{:b97_1p_xc}, ::Type{Float64}) = (; a0 = 0.15, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.9253, 2.027, -7.3431, 0.0, 0.0), css = (0.2228, 1.3678, -1.5068, 0.0, 0.0), cx = (0.8773, 0.2149, 1.5204, 0.0, 0.0))
_math_defaults(::Val{:b97_1p_xc}, ::Type{Float32}) = (; a0 = 0.15f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.9253f0, 2.027f0, -7.3431f0, 0.0f0, 0.0f0), css = (0.2228f0, 1.3678f0, -1.5068f0, 0.0f0, 0.0f0), cx = (0.8773f0, 0.2149f0, 1.5204f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:b97_1p_xc}, ::Type{BigFloat}) = (; a0 = big"0.15", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.9253", big"2.027", big"-7.3431", big"0.0", big"0.0"), css = (big"0.2228", big"1.3678", big"-1.5068", big"0.0", big"0.0"), cx = (big"0.8773", big"0.2149", big"1.5204", big"0.0", big"0.0"))
_math_file(::Val{:b97_2_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_2_xc}) = 1.0e-14
_math_external(::Val{:b97_2_xc}) = ()
_math_defaults(::Val{:b97_2_xc}, ::Type{Float64}) = (; a0 = 0.21, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.999849, 1.40626, -7.4406, 0.0, 0.0), css = (0.585808, -0.691682, 0.394796, 0.0, 0.0), cx = (0.827642, 0.04784, 1.76125, 0.0, 0.0))
_math_defaults(::Val{:b97_2_xc}, ::Type{Float32}) = (; a0 = 0.21f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.999849f0, 1.40626f0, -7.4406f0, 0.0f0, 0.0f0), css = (0.585808f0, -0.691682f0, 0.394796f0, 0.0f0, 0.0f0), cx = (0.827642f0, 0.04784f0, 1.76125f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:b97_2_xc}, ::Type{BigFloat}) = (; a0 = big"0.21", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.999849", big"1.40626", big"-7.4406", big"0.0", big"0.0"), css = (big"0.585808", big"-0.691682", big"0.394796", big"0.0", big"0.0"), cx = (big"0.827642", big"0.04784", big"1.76125", big"0.0", big"0.0"))
_math_file(::Val{:b97_3_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_3_xc}) = 1.0e-14
_math_external(::Val{:b97_3_xc}) = ()
_math_defaults(::Val{:b97_3_xc}, ::Type{Float64}) = (; a0 = 0.269288, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (1.13383, -2.811967, 7.431302, -1.969342, -11.74423), css = (0.5623649, -1.32298, 6.359191, -7.464002, 1.827082), cx = (0.7334648, 0.292527, 3.338789, -10.51158, 10.60907))
_math_defaults(::Val{:b97_3_xc}, ::Type{Float32}) = (; a0 = 0.269288f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (1.13383f0, -2.811967f0, 7.431302f0, -1.969342f0, -11.74423f0), css = (0.5623649f0, -1.32298f0, 6.359191f0, -7.464002f0, 1.827082f0), cx = (0.7334648f0, 0.292527f0, 3.338789f0, -10.51158f0, 10.60907f0))
_math_defaults(::Val{:b97_3_xc}, ::Type{BigFloat}) = (; a0 = big"0.2692880", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"1.13383", big"-2.811967", big"7.431302", big"-1.969342", big"-11.74423"), css = (big"0.5623649", big"-1.32298", big"6.359191", big"-7.464002", big"1.827082"), cx = (big"0.7334648", big"0.292527", big"3.338789", big"-10.51158", big"10.60907"))
_math_file(::Val{:b97_3c_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_3c_xc}) = 1.0e-14
_math_external(::Val{:b97_3c_xc}) = ()
_math_defaults(::Val{:b97_3c_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.635047, 5.532103, -15.301575, 0.0, 0.0), css = (0.543788, -1.44442, 1.637436, 0.0, 0.0), cx = (1.076616, -0.469912, 3.322442, 0.0, 0.0))
_math_defaults(::Val{:b97_3c_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.635047f0, 5.532103f0, -15.301575f0, 0.0f0, 0.0f0), css = (0.543788f0, -1.44442f0, 1.637436f0, 0.0f0, 0.0f0), cx = (1.076616f0, -0.469912f0, 3.322442f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:b97_3c_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.635047", big"5.532103", big"-15.301575", big"0.0", big"0.0"), css = (big"0.543788", big"-1.444420", big"1.637436", big"0.0", big"0.0"), cx = (big"1.076616", big"-0.469912", big"3.322442", big"0.0", big"0.0"))
_math_file(::Val{:b97_d_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_d_xc}) = 1.0e-14
_math_external(::Val{:b97_d_xc}) = ()
_math_defaults(::Val{:b97_d_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.69041, 6.3027, -14.9712, 0.0, 0.0), css = (0.2234, -1.56208, 1.94293, 0.0, 0.0), cx = (1.08662, -0.52127, 3.25429, 0.0, 0.0))
_math_defaults(::Val{:b97_d_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.69041f0, 6.3027f0, -14.9712f0, 0.0f0, 0.0f0), css = (0.2234f0, -1.56208f0, 1.94293f0, 0.0f0, 0.0f0), cx = (1.08662f0, -0.52127f0, 3.25429f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:b97_d_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.69041", big"6.3027", big"-14.9712", big"0.0", big"0.0"), css = (big"0.2234", big"-1.56208", big"1.94293", big"0.0", big"0.0"), cx = (big"1.08662", big"-0.52127", big"3.25429", big"0.0", big"0.0"))
_math_file(::Val{:b97_gga1_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_gga1_xc}) = 1.0e-14
_math_external(::Val{:b97_gga1_xc}) = ()
_math_defaults(::Val{:b97_gga1_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.7961, 5.706, -14.982, 0.0, 0.0), css = (0.4883, -2.117, 2.3235, 0.0, 0.0), cx = (1.1068, -0.8765, 4.2639, 0.0, 0.0))
_math_defaults(::Val{:b97_gga1_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.7961f0, 5.706f0, -14.982f0, 0.0f0, 0.0f0), css = (0.4883f0, -2.117f0, 2.3235f0, 0.0f0, 0.0f0), cx = (1.1068f0, -0.8765f0, 4.2639f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:b97_gga1_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.7961", big"5.706", big"-14.982", big"0.0", big"0.0"), css = (big"0.4883", big"-2.117", big"2.3235", big"0.0", big"0.0"), cx = (big"1.1068", big"-0.8765", big"4.2639", big"0.0", big"0.0"))
_math_file(::Val{:b97_k_xc}) = Val(:b97_xc)
_math_density(::Val{:b97_k_xc}) = 1.0e-14
_math_external(::Val{:b97_k_xc}) = ()
_math_defaults(::Val{:b97_k_xc}, ::Type{Float64}) = (; a0 = 0.42, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (1.58613, -6.20977, 6.46106, 0.0, 0.0), css = (0.12355, 2.65399, -3.20694, 0.0, 0.0), cx = (0.507863, 1.46873, -1.51301, 0.0, 0.0))
_math_defaults(::Val{:b97_k_xc}, ::Type{Float32}) = (; a0 = 0.42f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (1.58613f0, -6.20977f0, 6.46106f0, 0.0f0, 0.0f0), css = (0.12355f0, 2.65399f0, -3.20694f0, 0.0f0, 0.0f0), cx = (0.507863f0, 1.46873f0, -1.51301f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:b97_k_xc}, ::Type{BigFloat}) = (; a0 = big"0.42", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"1.58613", big"-6.20977", big"6.46106", big"0.0", big"0.0"), css = (big"0.12355", big"2.65399", big"-3.20694", big"0.0", big"0.0"), cx = (big"0.507863", big"1.46873", big"-1.51301", big"0.0", big"0.0"))
_math_file(::Val{:hcth_120_xc}) = Val(:b97_xc)
_math_density(::Val{:hcth_120_xc}) = 1.0e-14
_math_external(::Val{:hcth_120_xc}) = ()
_math_defaults(::Val{:hcth_120_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.51473, 6.92982, -24.7073, 23.1098, -11.3234), css = (0.489508, -0.260699, 0.432917, -1.99247, 2.48531), cx = (1.09163, -0.747215, 5.07833, -4.10746, 1.17173))
_math_defaults(::Val{:hcth_120_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.51473f0, 6.92982f0, -24.7073f0, 23.1098f0, -11.3234f0), css = (0.489508f0, -0.260699f0, 0.432917f0, -1.99247f0, 2.48531f0), cx = (1.09163f0, -0.747215f0, 5.07833f0, -4.10746f0, 1.17173f0))
_math_defaults(::Val{:hcth_120_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.51473", big"6.92982", big"-24.7073", big"23.1098", big"-11.3234"), css = (big"0.489508", big"-0.260699", big"0.432917", big"-1.99247", big"2.48531"), cx = (big"1.09163", big"-0.747215", big"5.07833", big"-4.10746", big"1.17173"))
_math_file(::Val{:hcth_147_xc}) = Val(:b97_xc)
_math_density(::Val{:hcth_147_xc}) = 1.0e-14
_math_external(::Val{:hcth_147_xc}) = ()
_math_defaults(::Val{:hcth_147_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.542352, 7.01464, -28.3822, 35.0329, -20.4284), css = (0.562576, 0.0171436, -1.30636, 1.05747, 0.885429), cx = (1.09025, -0.799194, 5.57212, -5.8676, 3.04544))
_math_defaults(::Val{:hcth_147_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.542352f0, 7.01464f0, -28.3822f0, 35.0329f0, -20.4284f0), css = (0.562576f0, 0.0171436f0, -1.30636f0, 1.05747f0, 0.885429f0), cx = (1.09025f0, -0.799194f0, 5.57212f0, -5.8676f0, 3.04544f0))
_math_defaults(::Val{:hcth_147_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.542352", big"7.01464", big"-28.3822", big"35.0329", big"-20.4284"), css = (big"0.562576", big"0.0171436", big"-1.30636", big"1.05747", big"0.885429"), cx = (big"1.09025", big"-0.799194", big"5.57212", big"-5.8676", big"3.04544"))
_math_file(::Val{:hcth_407_xc}) = Val(:b97_xc)
_math_density(::Val{:hcth_407_xc}) = 1.0e-14
_math_external(::Val{:hcth_407_xc}) = ()
_math_defaults(::Val{:hcth_407_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.589076, 4.42374, -19.2218, 42.5721, -42.0052), css = (1.18777, -2.40292, 5.61741, -9.17923, 6.24798), cx = (1.08184, -0.518339, 3.42562, -2.62901, 2.28855))
_math_defaults(::Val{:hcth_407_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.589076f0, 4.42374f0, -19.2218f0, 42.5721f0, -42.0052f0), css = (1.18777f0, -2.40292f0, 5.61741f0, -9.17923f0, 6.24798f0), cx = (1.08184f0, -0.518339f0, 3.42562f0, -2.62901f0, 2.28855f0))
_math_defaults(::Val{:hcth_407_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.589076", big"4.42374", big"-19.2218", big"42.5721", big"-42.0052"), css = (big"1.18777", big"-2.40292", big"5.61741", big"-9.17923", big"6.24798"), cx = (big"1.08184", big"-0.518339", big"3.42562", big"-2.62901", big"2.28855"))
_math_file(::Val{:hcth_407p_xc}) = Val(:b97_xc)
_math_density(::Val{:hcth_407p_xc}) = 1.0e-14
_math_external(::Val{:hcth_407p_xc}) = ()
_math_defaults(::Val{:hcth_407p_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.73604, 3.027, -10.075, 20.611, -29.418), css = (0.80302, -1.0479, 4.9807, -12.89, 9.6446), cx = (1.08018, -0.4117, 2.4368, 1.389, -1.3529))
_math_defaults(::Val{:hcth_407p_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.73604f0, 3.027f0, -10.075f0, 20.611f0, -29.418f0), css = (0.80302f0, -1.0479f0, 4.9807f0, -12.89f0, 9.6446f0), cx = (1.08018f0, -0.4117f0, 2.4368f0, 1.389f0, -1.3529f0))
_math_defaults(::Val{:hcth_407p_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.73604", big"3.027", big"-10.075", big"20.611", big"-29.418"), css = (big"0.80302", big"-1.0479", big"4.9807", big"-12.89", big"9.6446"), cx = (big"1.08018", big"-0.4117", big"2.4368", big"1.389", big"-1.3529"))
_math_file(::Val{:hcth_93_xc}) = Val(:b97_xc)
_math_density(::Val{:hcth_93_xc}) = 1.0e-14
_math_external(::Val{:hcth_93_xc}) = ()
_math_defaults(::Val{:hcth_93_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.729974, 3.35287, -11.543, 8.08564, -4.47857), css = (0.222601, -0.0338622, -0.012517, -0.802496, 1.55396), cx = (1.0932, -0.744056, 5.5992, -6.78549, 4.49357))
_math_defaults(::Val{:hcth_93_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.729974f0, 3.35287f0, -11.543f0, 8.08564f0, -4.47857f0), css = (0.222601f0, -0.0338622f0, -0.012517f0, -0.802496f0, 1.55396f0), cx = (1.0932f0, -0.744056f0, 5.5992f0, -6.78549f0, 4.49357f0))
_math_defaults(::Val{:hcth_93_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.729974", big"3.35287", big"-11.543", big"8.08564", big"-4.47857"), css = (big"0.222601", big"-0.0338622", big"-0.012517", big"-0.802496", big"1.55396"), cx = (big"1.0932", big"-0.744056", big"5.5992", big"-6.78549", big"4.49357"))
_math_file(::Val{:hcth_p14_xc}) = Val(:b97_xc)
_math_density(::Val{:hcth_p14_xc}) = 1.0e-14
_math_external(::Val{:hcth_p14_xc}) = ()
_math_defaults(::Val{:hcth_p14_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.0821827, 4.56466, -13.5529, 13.382, -3.17493), css = (2.82414, 0.0318843, -1.78512, 2.39795, -0.876909), cx = (1.03161, -0.360781, 3.51994, -4.95944, 2.41165))
_math_defaults(::Val{:hcth_p14_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.0821827f0, 4.56466f0, -13.5529f0, 13.382f0, -3.17493f0), css = (2.82414f0, 0.0318843f0, -1.78512f0, 2.39795f0, -0.876909f0), cx = (1.03161f0, -0.360781f0, 3.51994f0, -4.95944f0, 2.41165f0))
_math_defaults(::Val{:hcth_p14_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.0821827", big"4.56466", big"-13.5529", big"13.382", big"-3.17493"), css = (big"2.82414", big"0.0318843", big"-1.78512", big"2.39795", big"-0.876909"), cx = (big"1.03161", big"-0.360781", big"3.51994", big"-4.95944", big"2.41165"))
_math_file(::Val{:hcth_p76_xc}) = Val(:b97_xc)
_math_density(::Val{:hcth_p76_xc}) = 1.0e-14
_math_external(::Val{:hcth_p76_xc}) = ()
_math_defaults(::Val{:hcth_p76_xc}, ::Type{Float64}) = (; a0 = 0.0, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.192949, -5.73335, 50.8757, -135.475, 101.268), css = (-3.92143, -1.10098, -0.091405, -0.859723, 2.07184), cx = (1.16525, -0.583033, 2.51769, 3.81278, -5.45906))
_math_defaults(::Val{:hcth_p76_xc}, ::Type{Float32}) = (; a0 = 0.0f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.192949f0, -5.73335f0, 50.8757f0, -135.475f0, 101.268f0), css = (-3.92143f0, -1.10098f0, -0.091405f0, -0.859723f0, 2.07184f0), cx = (1.16525f0, -0.583033f0, 2.51769f0, 3.81278f0, -5.45906f0))
_math_defaults(::Val{:hcth_p76_xc}, ::Type{BigFloat}) = (; a0 = big"0.0", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.192949", big"-5.73335", big"50.8757", big"-135.475", big"101.268"), css = (big"-3.92143", big"-1.10098", big"-0.091405", big"-0.859723", big"2.07184"), cx = (big"1.16525", big"-0.583033", big"2.51769", big"3.81278", big"-5.45906"))
_math_file(::Val{:sb98_1a_xc}) = Val(:b97_xc)
_math_density(::Val{:sb98_1a_xc}) = 1.0e-14
_math_external(::Val{:sb98_1a_xc}) = ()
_math_defaults(::Val{:sb98_1a_xc}, ::Type{Float64}) = (; a0 = 0.229015, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.975483, 0.398379, -3.7354, 0.0, 0.0), css = (-0.817637, -0.054676, 0.592163, 0.0, 0.0), cx = (0.845975, 0.228183, 0.749949, 0.0, 0.0))
_math_defaults(::Val{:sb98_1a_xc}, ::Type{Float32}) = (; a0 = 0.229015f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.975483f0, 0.398379f0, -3.7354f0, 0.0f0, 0.0f0), css = (-0.817637f0, -0.054676f0, 0.592163f0, 0.0f0, 0.0f0), cx = (0.845975f0, 0.228183f0, 0.749949f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:sb98_1a_xc}, ::Type{BigFloat}) = (; a0 = big"0.229015", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.975483", big"0.398379", big"-3.7354", big"0.0", big"0.0"), css = (big"-0.817637", big"-0.054676", big"0.592163", big"0.0", big"0.0"), cx = (big"0.845975", big"0.228183", big"0.749949", big"0.0", big"0.0"))
_math_file(::Val{:sb98_1b_xc}) = Val(:b97_xc)
_math_density(::Val{:sb98_1b_xc}) = 1.0e-14
_math_external(::Val{:sb98_1b_xc}) = ()
_math_defaults(::Val{:sb98_1b_xc}, ::Type{Float64}) = (; a0 = 0.199352, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.977621, 0.931199, -4.76973, 0.0, 0.0), css = (1.44946, -2.37073, 2.13564, 0.0, 0.0), cx = (0.800103, -0.084192, 1.47742, 0.0, 0.0))
_math_defaults(::Val{:sb98_1b_xc}, ::Type{Float32}) = (; a0 = 0.199352f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.977621f0, 0.931199f0, -4.76973f0, 0.0f0, 0.0f0), css = (1.44946f0, -2.37073f0, 2.13564f0, 0.0f0, 0.0f0), cx = (0.800103f0, -0.084192f0, 1.47742f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:sb98_1b_xc}, ::Type{BigFloat}) = (; a0 = big"0.199352", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.977621", big"0.931199", big"-4.76973", big"0.0", big"0.0"), css = (big"1.44946", big"-2.37073", big"2.13564", big"0.0", big"0.0"), cx = (big"0.800103", big"-0.084192", big"1.47742", big"0.0", big"0.0"))
_math_file(::Val{:sb98_1c_xc}) = Val(:b97_xc)
_math_density(::Val{:sb98_1c_xc}) = 1.0e-14
_math_external(::Val{:sb98_1c_xc}) = ()
_math_defaults(::Val{:sb98_1c_xc}, ::Type{Float64}) = (; a0 = 0.192416, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.939269, 0.898121, -4.91276, 0.0, 0.0), css = (0.262077, 2.12576, -2.30465, 0.0, 0.0), cx = (0.810936, 0.49609, 0.772385, 0.0, 0.0))
_math_defaults(::Val{:sb98_1c_xc}, ::Type{Float32}) = (; a0 = 0.192416f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.939269f0, 0.898121f0, -4.91276f0, 0.0f0, 0.0f0), css = (0.262077f0, 2.12576f0, -2.30465f0, 0.0f0, 0.0f0), cx = (0.810936f0, 0.49609f0, 0.772385f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:sb98_1c_xc}, ::Type{BigFloat}) = (; a0 = big"0.192416", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.939269", big"0.898121", big"-4.91276", big"0.0", big"0.0"), css = (big"0.262077", big"2.12576", big"-2.30465", big"0.0", big"0.0"), cx = (big"0.810936", big"0.49609", big"0.772385", big"0.0", big"0.0"))
_math_file(::Val{:sb98_2a_xc}) = Val(:b97_xc)
_math_density(::Val{:sb98_2a_xc}) = 1.0e-14
_math_external(::Val{:sb98_2a_xc}) = ()
_math_defaults(::Val{:sb98_2a_xc}, ::Type{Float64}) = (; a0 = 0.232055, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.964641, 0.050527, -3.01966, 0.0, 0.0), css = (1.26686, 1.67146, -1.22565, 0.0, 0.0), cx = (0.7492, 0.402322, 0.620779, 0.0, 0.0))
_math_defaults(::Val{:sb98_2a_xc}, ::Type{Float32}) = (; a0 = 0.232055f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.964641f0, 0.050527f0, -3.01966f0, 0.0f0, 0.0f0), css = (1.26686f0, 1.67146f0, -1.22565f0, 0.0f0, 0.0f0), cx = (0.7492f0, 0.402322f0, 0.620779f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:sb98_2a_xc}, ::Type{BigFloat}) = (; a0 = big"0.232055", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.964641", big"0.050527", big"-3.01966", big"0.0", big"0.0"), css = (big"1.26686", big"1.67146", big"-1.22565", big"0.0", big"0.0"), cx = (big"0.7492", big"0.402322", big"0.620779", big"0.0", big"0.0"))
_math_file(::Val{:sb98_2b_xc}) = Val(:b97_xc)
_math_density(::Val{:sb98_2b_xc}) = 1.0e-14
_math_external(::Val{:sb98_2b_xc}) = ()
_math_defaults(::Val{:sb98_2b_xc}, ::Type{Float64}) = (; a0 = 0.237978, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.965362, 0.8633, -4.61778, 0.0, 0.0), css = (0.170473, 1.24051, -0.862711, 0.0, 0.0), cx = (0.770587, 0.180767, 0.955246, 0.0, 0.0))
_math_defaults(::Val{:sb98_2b_xc}, ::Type{Float32}) = (; a0 = 0.237978f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.965362f0, 0.8633f0, -4.61778f0, 0.0f0, 0.0f0), css = (0.170473f0, 1.24051f0, -0.862711f0, 0.0f0, 0.0f0), cx = (0.770587f0, 0.180767f0, 0.955246f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:sb98_2b_xc}, ::Type{BigFloat}) = (; a0 = big"0.237978", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.965362", big"0.8633", big"-4.61778", big"0.0", big"0.0"), css = (big"0.170473", big"1.24051", big"-0.862711", big"0.0", big"0.0"), cx = (big"0.770587", big"0.180767", big"0.955246", big"0.0", big"0.0"))
_math_file(::Val{:sb98_2c_xc}) = Val(:b97_xc)
_math_density(::Val{:sb98_2c_xc}) = 1.0e-14
_math_external(::Val{:sb98_2c_xc}) = ()
_math_defaults(::Val{:sb98_2c_xc}, ::Type{Float64}) = (; a0 = 0.219847, gamma_os = 0.006, gamma_ss = 0.2, gamma_x = 0.004, copp = (0.934715, 1.14105, -5.33398, 0.0, 0.0), css = (-0.120163, 2.82332, -2.59412, 0.0, 0.0), cx = (0.790194, 0.400271, 0.832857, 0.0, 0.0))
_math_defaults(::Val{:sb98_2c_xc}, ::Type{Float32}) = (; a0 = 0.219847f0, gamma_os = 0.006f0, gamma_ss = 0.2f0, gamma_x = 0.004f0, copp = (0.934715f0, 1.14105f0, -5.33398f0, 0.0f0, 0.0f0), css = (-0.120163f0, 2.82332f0, -2.59412f0, 0.0f0, 0.0f0), cx = (0.790194f0, 0.400271f0, 0.832857f0, 0.0f0, 0.0f0))
_math_defaults(::Val{:sb98_2c_xc}, ::Type{BigFloat}) = (; a0 = big"0.219847", gamma_os = big"0.006", gamma_ss = big"0.2", gamma_x = big"0.004", copp = (big"0.934715", big"1.14105", big"-5.33398", big"0.0", big"0.0"), css = (big"-0.120163", big"2.82332", big"-2.59412", big"0.0", big"0.0"), cx = (big"0.790194", big"0.400271", big"0.832857", big"0.0", big"0.0"))
_math_constants(::Val{:b97_xc}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 1.5874010519681996, _r1_2 = 0.5)
_math_constants(::Val{:b97_xc}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 1.587401f0, _r1_2 = 0.5f0)
_math_constants(::Val{:b97_xc}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:b97_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_2) = _math_constants(Val(:b97_xc), _R)
    (; gamma_os) = _q
    _q1 = _r1_2 * gamma_os
    return MathGGA{:b97_xc, _T, _P}((; _q..., _q1), (; lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:b97_xc}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:b97_xc), _R)
    (; css, cx, gamma_ss, gamma_x) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> (_math_rpow(_u1, Val(4), Val(3)), _math_rpow(_u1, Val(-8), Val(3)), _component_same(_c.lda_c_pw, _u1))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v5 = _v2[3]
    _v7 = _math_through(
        @inline(
            function (_u6)
                local _wx_s_ = fast_div(_u6, 1 + gamma_x * _u6)
                local wx_s = gamma_x * _wx_s_
                local _wss_s_ = fast_div(_u6, 1 + gamma_ss * _u6)
                local wss_s = gamma_ss * _wss_s_
                return (_math_poly(wx_s, cx), _math_poly(wss_s, css))
            end
        ), sigma_s * _v4
    )
    _v8 = _v7[1]
    _v9 = _v7[2]
    Epar_s = _component_channel_of(_s, _v5) * _v9
    return (; energy = _c1 * (_v3 * _v8), Epar = Epar_s, _same_lda_c_pw = _v5)
end

@inline function _math_total(_f::MathGGA{:b97_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, copp) = _f.params
    Epar_a = _a.Epar
    Epar_b = _b.Epar
    _same_lda_c_pw_a = _a._same_lda_c_pw
    _same_lda_c_pw_b = _b._same_lda_c_pw
    n_a = _p.a.n
    n_b = _p.b.n
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    _xav2_ = sigma_a * _math_rpow(n_a, Val(-8), Val(3)) + sigma_b * _math_rpow(n_b, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _wos_ = fast_div(_u1, 1 + _q1 * _u1)
                local wos = _q1 * _wos_
                return _math_poly(wos, copp)
            end
        ), _xav2_
    )
    Eopp = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_b) * _v2
    return Epar_a + Epar_b + Eopp
end

@inline function _math_total(_f::MathGGA{:b97_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c2) = _math_constants(Val(:b97_xc), _R)
    (; _q1, copp) = _f.params
    Epar_a = _a.Epar
    _same_lda_c_pw_a = _a._same_lda_c_pw
    n = _p.n
    sigma = _p.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c2 * _u1
                local _xav2_ = _v2 + _v2
                local _wos_ = fast_div(_xav2_, 1 + _q1 * _xav2_)
                local wos = _q1 * _wos_
                return _math_poly(wos, copp)
            end
        ), sigma * _math_rpow(n, Val(-8), Val(3))
    )
    Eopp = _component_opposite(_c.lda_c_pw, _p, _same_lda_c_pw_a, _same_lda_c_pw_a) * _v3
    return Epar_a + Epar_a + Eopp
end

_math_shape(::MathGGA{:b97_xc}) = _ChannelsAndTotal()
kind(::MathGGA{:b97_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathGGA{:b97_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
