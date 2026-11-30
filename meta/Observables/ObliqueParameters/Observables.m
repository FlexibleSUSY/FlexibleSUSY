(* oblique parameters S, T, U of new physics at one loop, see
   src/oblique_parameters.hpp; usage: ObliqueParameters[S], [T] or [U] *)
DefineObservable[
   FlexibleSUSYObservable`ObliqueParameters[stuName_],
   GetObservableType        -> CConversion`ScalarType[CConversion`realScalarCType],
   GetObservableName        -> "oblique_stuName",
   GetObservableDescription -> "stuName parameter (1-loop BSM)",
   CalculateObservable      -> "calculate_oblique_parameters(model, qedqcd).stuName",
   GetObservablePrototype   -> "calculate_oblique_parameters(auto model, auto qedqcd)"
];
