template <>
double CLASSNAME::get_partial_width<PseudoscalarHiggs, bar<DownTypeQuark>::type, DownTypeQuark>(
   const context_base& context,
   typename field_indices<PseudoscalarHiggs>::type const& indexIn,
   typename field_indices<bar<DownTypeQuark>::type>::type const& indexOut1,
   typename field_indices<DownTypeQuark>::type const& indexOut2)
{
   if (indexIn.at(0) < info::number_of_neutral_goldstones) {
      throw OutOfBoundsError("Error in " + create_process_string<PseudoscalarHiggs,bar<DownTypeQuark>::type, DownTypeQuark>(indexIn, indexOut1, indexOut2) + " decay. Decaying particle is a Goldstone.");
   }

   // get HQQbar vertex
   // we don't use amplitude_squared here because we need both this vertex
   // both with running and pole masses
   const auto indices = concatenate(indexOut1, indexOut2, indexIn);
   const auto HQQbarVertexDR = Vertex<bar<DownTypeQuark>::type, DownTypeQuark, PseudoscalarHiggs>::evaluate(indices, context);

   const double mAOS = context.physical_mass<PseudoscalarHiggs>(indexIn);
   const double flux = 1./(2.*mAOS);

   static constexpr double color_factor = squared_color_generator<PseudoscalarHiggs, bar<DownTypeQuark>::type, DownTypeQuark>();

   if (indexOut1 != indexOut2) {
      const double mdqOS1 = context.physical_mass<DownTypeQuark>(indexOut1);
      const double mdqOS2 = context.physical_mass<DownTypeQuark>(indexOut2);
      if (mAOS > mdqOS1 + mdqOS2 && (!is_zero(HQQbarVertexDR.left()) ||
                                     !is_zero(HQQbarVertexDR.right()))) {
         const auto xOS1 = Sqr(mdqOS1/mAOS);
         const auto xOS2 = Sqr(mdqOS2/mAOS);
         const double phase_space = 1./(8.*Pi) * std::sqrt(KallenLambda(1., xOS1, xOS2));
         return flux * phase_space * color_factor * amplitude_squared<PseudoscalarHiggs, bar<DownTypeQuark>::type, DownTypeQuark>(context, indexIn, indexOut1, indexOut2);
      }
      return 0.;
   }

   const double mdqDR = context.mass<DownTypeQuark>(indexOut1);
   const double mdqOS = context.physical_mass<DownTypeQuark>(indexOut1);
   if(is_zero(mdqDR) || is_zero(mdqOS)) {
      throw std::runtime_error(
         create_process_string<PseudoscalarHiggs,bar<DownTypeQuark>::type, DownTypeQuark>(indexIn, indexOut1, indexOut2)
            + ": Down-type quark cannot be massless. Aborting."
      );
   }
   const auto xOS = Sqr(mdqOS/mAOS);
   const auto xDR = Sqr(mdqDR/mAOS);

   // below the threshold the decay into a quark pair is closed; the
   // effective coupling (used by HiggsTools and Lilith) is then the
   // tree-level one, as for a closed decay into up-type quarks, without
   // its sign, as the couplings of the open channels come from widths.  Only
   // the SM quarks (generations 1-3) have effective couplings; further
   // generations are BSM quarks.
   if (4.*std::max(xDR, xOS) > 1.) {
      if (indexOut1.at(0) < 3 &&
          (flexibledecay_settings.get(
              FlexibleDecay_settings::call_higgstools) != 0 ||
           flexibledecay_settings.get(FlexibleDecay_settings::call_lilith) !=
              0 ||
           flexibledecay_settings.get(
              FlexibleDecay_settings::calculate_normalized_effc) != 0)) {
         const auto HQQbarVertexP =
            0.5 * (HQQbarVertexDR.right() - HQQbarVertexDR.left());
         neutral_higgs_effc.add_coupling(
            field_as_string<PseudoscalarHiggs>(indexIn),
            {bar<DownTypeQuark>::pdgids.at(indexOut1.at(0)),
             DownTypeQuark::pdgids.at(indexOut2.at(0))},
            std::pair<std::string, std::complex<double>>{
               field_as_string<PseudoscalarHiggs>(indexIn) + "-" +
                  field_as_string<bar<DownTypeQuark>::type>(indexOut1) + "-" +
                  field_as_string<DownTypeQuark>(indexOut2),
               std::abs(std::imag(HQQbarVertexP)) * 1i},
            0 // decay channel kinematically closed, doesn't contribute to total
              // width
         );
      }
      return 0.;
   }

   const auto betaOS = std::sqrt(1.-4.*xOS);
   const auto betaDR = std::sqrt(1.-4.*xDR);

   const double phase_spaceDR = 1./(8.*Pi) * std::sqrt(KallenLambda(1., xDR, xDR));
   const double phase_spaceOS = 1./(8.*Pi) * std::sqrt(KallenLambda(1., xOS, xOS));

   const auto HQQbarVertexDR_P = 0.5*(HQQbarVertexDR.right() - HQQbarVertexDR.left());

   double amp2DR_P = 0;
   double amp2OS_P = 0;
   amp2DR_P = Sqr(mAOS) *
              2*std::norm(HQQbarVertexDR_P);
   amp2OS_P = Sqr(mAOS) *
              2*std::norm(HQQbarVertexDR_P) * Sqr(mdqOS / mdqDR);

   const int Nf = number_of_active_flavours(qedqcd, mAOS);
   if (Nf < 5) {
      problems.add_warning(
         create_process_string<PseudoscalarHiggs,bar<DownTypeQuark>::type, DownTypeQuark>(indexIn, indexOut1, indexOut2)
            + ": Cannot determine the number of active quark flavours. Disabling higher-order corrections."
      );
   }

   if (flexibledecay_settings.get_decay_corrections().sm > 0 && Nf >= 5) {
         double alpha_s_red;
         double Y_conversion = 1.;
         switch (Nf) {
            case 5: {
               const auto& qedqcd_ = get_qedqcd_at(mAOS);
               alpha_s_red = qedqcd_.displayAlpha(softsusy::ALPHAS)/Pi;
               Y_conversion = Sqr(qedqcd_.displayDownQuarkRunningMass(indexOut1.at(0))/mdqDR);
               break;
            }
            case 6:
               alpha_s_red = get_alphas(context)/Pi;
               break;
            default:
               throw std::runtime_error(
                  create_process_string<PseudoscalarHiggs,bar<DownTypeQuark>::type, DownTypeQuark>(indexIn, indexOut1, indexOut2)
                     + ": Cannot determine the number of active quark flavours"
               );
         }

         double deltaqq_QCD_DR_P = calc_Deltaqq(alpha_s_red, Nf, flexibledecay_settings);

         // 1L QED correction - eq. 17 in FD paper
         const double alpha_red = get_alpha(context)/Pi;
         const double deltaqq_QED_DR = 17./4.*Sqr(DownTypeQuark::electricCharge)*alpha_red;

         deltaqq_QCD_DR_P +=
            2.*(1. - 6.*xDR)/(1-4.*xDR)*(4./3. - std::log(xDR))*alpha_s_red +
            4./3.*alpha_s_red*calc_DeltaAh(betaDR);

         const double deltaqq_QCD_OS_P =
               4./3. * alpha_s_red * calc_DeltaAh(betaOS);

         const double deltaqq_QED_OS_P =
               alpha_red * Sqr(DownTypeQuark::electricCharge) * calc_DeltaAh(betaOS);

         const auto gbHoVEV_P = HQQbarVertexDR_P/context.mass<DownTypeQuark>(indexOut1);
         double deltaPhi2_P = 0.;
         double deltaqq_QCDxQED_DR = 0.;

         if (flexibledecay_settings.get_decay_corrections().sm > 1) {
            deltaqq_QCDxQED_DR =
               deltaqq_QCDxQED*Sqr(DownTypeQuark::electricCharge)*alpha_red*alpha_s_red;
            if (!is_zero(gbHoVEV_P)) {
               const double mtpole = qedqcd.displayPoleMt();
               const double lt = std::log(Sqr(mAOS/mtpole));
               const double lq = std::log(xDR);
               const auto Ahttindices = concatenate(std::array<int, 1> {2}, std::array<int, 1> {2}, indexIn);
               const auto Ahttbar = Vertex<bar<UpTypeQuark>::type, UpTypeQuark, PseudoscalarHiggs>::evaluate(Ahttindices, context);
               const auto Ahttbar_P = 0.5*(Ahttbar.right() - Ahttbar.left());
               const auto gtHoVEV_P = Ahttbar_P/context.mass<UpTypeQuark>({2});
               deltaPhi2_P = Sqr(alpha_s_red) * std::real(gtHoVEV_P/gbHoVEV_P) * (23/6. - lt + 1.0/6.0*Sqr(lq));
            }
         }

         amp2DR_P *= Y_conversion*(1. + deltaqq_QCD_DR_P + deltaqq_QED_DR + deltaqq_QCDxQED_DR + deltaPhi2_P);
         amp2OS_P *= 1. + deltaqq_QCD_OS_P + deltaqq_QED_OS_P;
   }

   // low x limit
   const double result_DR =
      flux * color_factor * phase_spaceDR * amp2DR_P;
   // high x limit
   const double result_OS =
      flux * color_factor * phase_spaceOS * amp2OS_P;

   const double result = (1-4.*xOS)*result_DR + 4*xOS*result_OS;

   if (flexibledecay_settings.get(FlexibleDecay_settings::call_higgstools) != 0 ||
       flexibledecay_settings.get(FlexibleDecay_settings::call_lilith) != 0 ||
       flexibledecay_settings.get(FlexibleDecay_settings::calculate_normalized_effc) != 0
   ) {
      const double remove_normalization = flux*phase_spaceOS*2*Sqr(mAOS);
      neutral_higgs_effc.add_coupling(
         field_as_string<PseudoscalarHiggs>(indexIn),
         {bar<DownTypeQuark>::pdgids.at(indexOut1.at(0)),
          DownTypeQuark::pdgids.at(indexOut2.at(0))},
         std::pair<std::string, std::complex<double>>{
            field_as_string<PseudoscalarHiggs>(indexIn) + "-" +
               field_as_string<bar<DownTypeQuark>::type>(indexOut1) + "-" +
               field_as_string<DownTypeQuark>(indexOut2),
            1i * std::sqrt(result / remove_normalization)},
         result);
   }

   return result;
}
