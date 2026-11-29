# Q550 v18.54v — Long-horizon phase-source discrimination

{
  "version": "v18.54v",
  "classification": "PAST_ONLY_PHASE_EXTRAPOLATION_LONG_HORIZON_DIAGNOSTIC_ONLY",
  "planned_ivps": 96,
  "successful_ivps": 96,
  "failed_ivps": 0,
  "trajectory_rows": 7776,
  "max_tested_horizon": 8.0,
  "oracle_policy": "oracle_future_phase uses future reconstructed phase solely as positive control",
  "phase_law_status": "Past-only Taylor jet is derived from past reconstructed phase, NOT from initial 11D state or phase ODE",
  "physical_clock": "Non-normalized rhs_material_xi generates clock during every integration",
  "no_certificate": [
    "autonomous phase law",
    "future-independent source identification",
    "global closure",
    "material memory",
    "self resonance"
  ],
  "endpoints": [
    {
      "case": "original__shared",
      "policy": "oracle_future_phase",
      "horizon": 0.25,
      "max_endpoint_q_error": 5.19449485108697e-10,
      "max_endpoint_V_error": 2.5124302580459846e-10,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 9.231596791486833e-15
    },
    {
      "case": "original__shared",
      "policy": "oracle_future_phase",
      "horizon": 0.5,
      "max_endpoint_q_error": 1.042571933462685e-09,
      "max_endpoint_V_error": 5.011117013017374e-10,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 9.141893656488385e-15
    },
    {
      "case": "original__shared",
      "policy": "oracle_future_phase",
      "horizon": 1.0,
      "max_endpoint_q_error": 2.098104891934438e-09,
      "max_endpoint_V_error": 1.0013577269030738e-09,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 1.5327515845353338e-14
    },
    {
      "case": "original__shared",
      "policy": "oracle_future_phase",
      "horizon": 2.0,
      "max_endpoint_q_error": 4.170783999158307e-09,
      "max_endpoint_V_error": 2.041471894424779e-09,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 2.4594824902059026e-14
    },
    {
      "case": "original__shared",
      "policy": "oracle_future_phase",
      "horizon": 4.0,
      "max_endpoint_q_error": 8.386028536607236e-09,
      "max_endpoint_V_error": 3.997624042544233e-09,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 4.2767601557621944e-14
    },
    {
      "case": "original__shared",
      "policy": "oracle_future_phase",
      "horizon": 8.0,
      "max_endpoint_q_error": 1.6763867596545103e-08,
      "max_endpoint_V_error": 8.082736918486268e-09,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 3.39933892131612e-14
    },
    {
      "case": "original__shared",
      "policy": "past_tangent",
      "horizon": 0.25,
      "max_endpoint_q_error": 5.194505913655734e-10,
      "max_endpoint_V_error": 2.512082716158345e-10,
      "max_endpoint_phase_error": 2.913047580932471e-11,
      "max_step_variation_q": 9.05411138231723e-15
    },
    {
      "case": "original__shared",
      "policy": "past_tangent",
      "horizon": 0.5,
      "max_endpoint_q_error": 1.0426076883035078e-09,
      "max_endpoint_V_error": 5.008753793513174e-10,
      "max_endpoint_phase_error": 8.525358197175592e-11,
      "max_step_variation_q": 3.299887540884585e-18
    },
    {
      "case": "original__shared",
      "policy": "past_tangent",
      "horizon": 1.0,
      "max_endpoint_q_error": 2.098434011352681e-09,
      "max_endpoint_V_error": 1.0007245034222216e-09,
      "max_endpoint_phase_error": 2.3866064680078125e-10,
      "max_step_variation_q": 8.996534504877232e-17
    },
    {
      "case": "original__shared",
      "policy": "past_tangent",
      "horizon": 2.0,
      "max_endpoint_q_error": 4.1727213527866665e-09,
      "max_endpoint_V_error": 2.0436062485935835e-09,
      "max_endpoint_phase_error": 2.1305446296082664e-10,
      "max_step_variation_q": 6.1080921618117814e-15
    },
    {
      "case": "original__shared",
      "policy": "past_tangent",
      "horizon": 4.0,
      "max_endpoint_q_error": 8.401250682359858e-09,
      "max_endpoint_V_error": 3.9860314210169415e-09,
      "max_endpoint_phase_error": 1.1477609973553626e-09,
      "max_step_variation_q": 1.2143526457793548e-14
    },
    {
      "case": "original__shared",
      "policy": "past_tangent",
      "horizon": 8.0,
      "max_endpoint_q_error": 1.682994779594798e-08,
      "max_endpoint_V_error": 8.084399561605012e-09,
      "max_endpoint_phase_error": 2.4081128202624313e-09,
      "max_step_variation_q": 2.1229442484883984e-14
    },
    {
      "case": "original__shared",
      "policy": "past_quadratic",
      "horizon": 0.25,
      "max_endpoint_q_error": 5.190786054772942e-10,
      "max_endpoint_V_error": 2.800082129880385e-10,
      "max_endpoint_phase_error": 5.521984647316458e-09,
      "max_step_variation_q": 3.1428687841956837e-15
    },
    {
      "case": "original__shared",
      "policy": "past_quadratic",
      "horizon": 0.5,
      "max_endpoint_q_error": 1.0519555461607634e-09,
      "max_endpoint_V_error": 1.0223911433546849e-09,
      "max_endpoint_phase_error": 2.2119206910531375e-08,
      "max_step_variation_q": 2.8391613061040668e-15
    },
    {
      "case": "original__shared",
      "policy": "past_quadratic",
      "horizon": 1.0,
      "max_endpoint_q_error": 3.3627548018040603e-09,
      "max_endpoint_V_error": 6.082369469128824e-09,
      "max_endpoint_phase_error": 8.857918132321174e-08,
      "max_step_variation_q": 7.030637291467067e-16
    },
    {
      "case": "original__shared",
      "policy": "past_quadratic",
      "horizon": 2.0,
      "max_endpoint_q_error": 2.97822433844114e-08,
      "max_endpoint_V_error": 2.7962018940042897e-08,
      "max_endpoint_phase_error": 3.554844223430109e-07,
      "max_step_variation_q": 1.3102897252247846e-16
    },
    {
      "case": "original__shared",
      "policy": "past_quadratic",
      "horizon": 4.0,
      "max_endpoint_q_error": 1.579074106029158e-07,
      "max_endpoint_V_error": 6.125347531969593e-08,
      "max_endpoint_phase_error": 1.4222332325175557e-06,
      "max_step_variation_q": 4.69767993027922e-16
    },
    {
      "case": "original__shared",
      "policy": "past_quadratic",
      "horizon": 8.0,
      "max_endpoint_q_error": 6.888170566258859e-07,
      "max_endpoint_V_error": 1.1908273296426518e-07,
      "max_endpoint_phase_error": 5.686749998901064e-06,
      "max_step_variation_q": 7.115704620108275e-16
    },
    {
      "case": "original__shared",
      "policy": "fixed_initial",
      "horizon": 0.25,
      "max_endpoint_q_error": 0.0008882434552837701,
      "max_endpoint_V_error": 0.006282019669965038,
      "max_endpoint_phase_error": 0.21108947871968553,
      "max_step_variation_q": 1.457167719820518e-16
    },
    {
      "case": "original__shared",
      "policy": "fixed_initial",
      "horizon": 0.5,
      "max_endpoint_q_error": 0.0068502769632011835,
      "max_endpoint_V_error": 0.023663741667132237,
      "max_endpoint_phase_error": 0.42217895741237843,
      "max_step_variation_q": 2.8449465006019636e-16
    },
    {
      "case": "original__shared",
      "policy": "fixed_initial",
      "horizon": 1.0,
      "max_endpoint_q_error": 0.04752251205135307,
      "max_endpoint_V_error": 0.07339043689785114,
      "max_endpoint_phase_error": 0.8443579147566034,
      "max_step_variation_q": 1.3877787807814457e-17
    },
    {
      "case": "original__shared",
      "policy": "fixed_initial",
      "horizon": 2.0,
      "max_endpoint_q_error": 0.19417850515970167,
      "max_endpoint_V_error": 0.09937927647844615,
      "max_endpoint_phase_error": 1.6887158302035825,
      "max_step_variation_q": 1.3877787807814457e-16
    },
    {
      "case": "original__shared",
      "policy": "fixed_initial",
      "horizon": 4.0,
      "max_endpoint_q_error": 0.22410952026896502,
      "max_endpoint_V_error": 0.05223239039331944,
      "max_endpoint_phase_error": 3.377431661128818,
      "max_step_variation_q": 5.551115123125783e-16
    },
    {
      "case": "original__shared",
      "policy": "fixed_initial",
      "horizon": 8.0,
      "max_endpoint_q_error": 0.07424661231233944,
      "max_endpoint_V_error": 0.05816277770929385,
      "max_endpoint_phase_error": 6.754863322370226,
      "max_step_variation_q": 4.6074255521944e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "oracle_future_phase",
      "horizon": 0.25,
      "max_endpoint_q_error": 5.257321784796115e-10,
      "max_endpoint_V_error": 2.542768442132569e-10,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 6.122117553072268e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "oracle_future_phase",
      "horizon": 0.5,
      "max_endpoint_q_error": 1.0551678796719878e-09,
      "max_endpoint_V_error": 5.071511390764156e-10,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 9.109475431677459e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "oracle_future_phase",
      "horizon": 1.0,
      "max_endpoint_q_error": 2.1234438945995134e-09,
      "max_endpoint_V_error": 1.0134461477928952e-09,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 3.3316404816996274e-17
    },
    {
      "case": "autonomous__autonomous",
      "policy": "oracle_future_phase",
      "horizon": 2.0,
      "max_endpoint_q_error": 4.221141746510624e-09,
      "max_endpoint_V_error": 2.0661948800722126e-09,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 5.934877807711253e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "oracle_future_phase",
      "horizon": 4.0,
      "max_endpoint_q_error": 8.487405187553285e-09,
      "max_endpoint_V_error": 4.045936478191003e-09,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 2.4654233955811302e-14
    },
    {
      "case": "autonomous__autonomous",
      "policy": "oracle_future_phase",
      "horizon": 8.0,
      "max_endpoint_q_error": 1.696649398833891e-08,
      "max_endpoint_V_error": 8.180543253306257e-09,
      "max_endpoint_phase_error": 0.0,
      "max_step_variation_q": 5.824513240228915e-14
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_tangent",
      "horizon": 0.25,
      "max_endpoint_q_error": 5.257331646781457e-10,
      "max_endpoint_V_error": 2.54241605858301e-10,
      "max_endpoint_phase_error": 2.98028268730377e-11,
      "max_step_variation_q": 3.7477197434200403e-17
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_tangent",
      "horizon": 0.5,
      "max_endpoint_q_error": 1.0551935828113594e-09,
      "max_endpoint_V_error": 5.069065761898662e-10,
      "max_endpoint_phase_error": 8.676703799892493e-11,
      "max_step_variation_q": 3.0243445839923364e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_tangent",
      "horizon": 1.0,
      "max_endpoint_q_error": 2.123787848167446e-09,
      "max_endpoint_V_error": 1.0128097019762772e-09,
      "max_endpoint_phase_error": 2.4231461281942757e-10,
      "max_step_variation_q": 6.966006154690695e-17
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_tangent",
      "horizon": 2.0,
      "max_endpoint_q_error": 4.2231168849851425e-09,
      "max_endpoint_V_error": 2.0683682315724105e-09,
      "max_endpoint_phase_error": 2.155289280381112e-10,
      "max_step_variation_q": 3.5291547510831006e-17
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_tangent",
      "horizon": 4.0,
      "max_endpoint_q_error": 8.502827715805247e-09,
      "max_endpoint_V_error": 4.034198763044405e-09,
      "max_endpoint_phase_error": 1.160300300284689e-09,
      "max_step_variation_q": 2.715820609279896e-14
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_tangent",
      "horizon": 8.0,
      "max_endpoint_q_error": 1.7033302227610665e-08,
      "max_endpoint_V_error": 8.182234892023266e-09,
      "max_endpoint_phase_error": 2.4350086391677905e-09,
      "max_step_variation_q": 7.368550552787122e-14
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_quadratic",
      "horizon": 0.25,
      "max_endpoint_q_error": 5.26016337220569e-10,
      "max_endpoint_V_error": 2.5744329896547334e-10,
      "max_endpoint_phase_error": 2.805360388435929e-09,
      "max_step_variation_q": 2.3230068829990074e-18
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_quadratic",
      "horizon": 0.5,
      "max_endpoint_q_error": 1.0626337379947945e-09,
      "max_endpoint_V_error": 6.468387517970009e-10,
      "max_endpoint_phase_error": 1.118899728425049e-08,
      "max_step_variation_q": 3.2012987002243753e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_quadratic",
      "horizon": 1.0,
      "max_endpoint_q_error": 2.5591845144791577e-09,
      "max_endpoint_V_error": 3.1300320687641695e-09,
      "max_endpoint_phase_error": 4.465123559782569e-08,
      "max_step_variation_q": 8.579865021665622e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_quadratic",
      "horizon": 2.0,
      "max_endpoint_q_error": 1.5703973379952948e-08,
      "max_endpoint_V_error": 1.402182395446099e-08,
      "max_endpoint_phase_error": 1.7742015501198694e-07,
      "max_step_variation_q": 2.402612359562224e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_quadratic",
      "horizon": 4.0,
      "max_endpoint_q_error": 7.832596463584072e-08,
      "max_endpoint_V_error": 3.1141609915468974e-08,
      "max_endpoint_phase_error": 7.093824354598155e-07,
      "max_step_variation_q": 1.5205525584572067e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "past_quadratic",
      "horizon": 8.0,
      "max_endpoint_q_error": 3.432095602239083e-07,
      "max_endpoint_V_error": 6.159294863538764e-08,
      "max_endpoint_phase_error": 2.839735934401233e-06,
      "max_step_variation_q": 1.3155043181284332e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "fixed_initial",
      "horizon": 0.25,
      "max_endpoint_q_error": 0.0008880637999116788,
      "max_endpoint_V_error": 0.0062807708345023515,
      "max_endpoint_phase_error": 0.21108947871790296,
      "max_step_variation_q": 2.17057274931598e-16
    },
    {
      "case": "autonomous__autonomous",
      "policy": "fixed_initial",
      "horizon": 0.5,
      "max_endpoint_q_error": 0.006849031097813302,
      "max_endpoint_V_error": 0.02365970397089379,
      "max_endpoint_phase_error": 0.42217895740864453,
      "max_step_variation_q": 5.429684479807406e-16
    },
    {
      "case": "autonomous__autonomous",
      "policy": "fixed_initial",
      "horizon": 1.0,
      "max_endpoint_q_error": 0.04751372811690576,
      "max_endpoint_V_error": 0.07337409078890966,
      "max_endpoint_phase_error": 0.8443579147485085,
      "max_step_variation_q": 6.938893903907228e-16
    },
    {
      "case": "autonomous__autonomous",
      "policy": "fixed_initial",
      "horizon": 2.0,
      "max_endpoint_q_error": 0.19415072212379605,
      "max_endpoint_V_error": 0.09937861016151292,
      "max_endpoint_phase_error": 1.6887158301971752,
      "max_step_variation_q": 1.1102230246251565e-16
    },
    {
      "case": "autonomous__autonomous",
      "policy": "fixed_initial",
      "horizon": 4.0,
      "max_endpoint_q_error": 0.2240938687497962,
      "max_endpoint_V_error": 0.05224441764003192,
      "max_endpoint_phase_error": 3.377431661123593,
      "max_step_variation_q": 1.6653345369377348e-15
    },
    {
      "case": "autonomous__autonomous",
      "policy": "fixed_initial",
      "horizon": 8.0,
      "max_endpoint_q_error": 0.07420791765490259,
      "max_endpoint_V_error": 0.05812173608695899,
      "max_endpoint_phase_error": 6.754863322361594,
      "max_step_variation_q": 1.472433286409114e-14
    }
  ],
  "failures": []
}
