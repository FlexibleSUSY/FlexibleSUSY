#include "observable_problems.hpp"
#include "observable_problems_format_slha.hpp"
#include <algorithm>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>


int errors = 0;


#define CHECK(cond) do {                                                \
      if (!(cond)) {                                                    \
         std::cerr << "Error in line " << __LINE__ << std::endl;        \
         errors++;                                                      \
      }                                                                 \
   } while (false)


flexiblesusy::Observable_problems setup_errors()
{
   flexiblesusy::Observable_problems op;

   {
      // the message must be copied, as the exception is destroyed
      // after the catch block
      const std::string msg("test exception");
      op.general.flag_thrown(msg);
   }
   op.general.flag_non_perturbative_running(1.0);
   op.general.flag_failed_rg_integration("too many steps", 2.0);
   op.a_muon.flag_non_perturbative_running(1.0);

   return op;
}


int count_lines(const flexiblesusy::Observable_problems& op)
{
   std::vector<std::string> str;
   copy_problem_strings(op, std::back_insert_iterator<std::vector<std::string>>(str));
   return str.size();
}


void test_empty()
{
   flexiblesusy::Observable_problems op;
   CHECK(!op.have_problem());
   CHECK(op.number_of_problems() == 0);
   CHECK(count_lines(op) == 0);
}


void test_error()
{
   flexiblesusy::Observable_problems op = setup_errors();
   CHECK(op.have_problem());
   CHECK(op.number_of_problems() == 4);
   CHECK(count_lines(op) == 4);
}

bool contains_line(const flexiblesusy::Observable_problems& op,
                   const std::string& line)
{
   std::vector<std::string> str;
   copy_problem_strings(
      op, std::back_insert_iterator<std::vector<std::string>>(str));
   return std::find(str.begin(), str.end(), line) != str.end();
}

void test_messages()
{
   const flexiblesusy::Observable_problems op = setup_errors();
   CHECK(op.general.get_thrown_message() == "test exception");
   CHECK(contains_line(op, "all observables: test exception"));
   CHECK(op.general.have_failed_rg_integration());
   CHECK(op.general.get_failed_rg_integration_reason() == "too many steps");
   CHECK(op.general.get_failed_rg_integration_scale() == 2.0);
   CHECK(contains_line(
      op,
      "all observables: RG integration failed (too many steps) at Q = 2 GeV"));

   flexiblesusy::Observable_problems op2;
   op2.general.flag_thrown("");
   CHECK(contains_line(op2, "all observables: unknown exception thrown"));

   flexiblesusy::Observable_problems op3;
   op3.general.flag_missing_tensor_coefficients("BrLToLP at one loop");
   CHECK(op3.have_problem());
   CHECK(op3.number_of_problems() == 1);
   CHECK(contains_line(
      op3, "BrLToLP at one loop: not calculated (NaN), the loop library has "
           "no tensor coefficients; use FlexibleSUSY[31] = 1 (COLLIER) or 2 "
           "(LoopTools)"));
}

void test_print()
{
   flexiblesusy::Observable_problems op = setup_errors();
   copy_problem_strings(op, std::ostream_iterator<std::string>(std::cout, "\n"));
}


void test_slha()
{
   flexiblesusy::Observable_problems op = setup_errors();
   slha_format_problems_and_warnings(op, std::ostream_iterator<std::string>(std::cout));
}


void test_ostream()
{
   flexiblesusy::Observable_problems op = setup_errors();
   std::cout << op;
}


int main()
{
   std::cout << "----- test empty struct ----------------------\n";
   test_empty();
   std::cout << "----- test problems --------------------------\n";
   test_error();
   std::cout << "----- test messages --------------------------\n";
   test_messages();
   std::cout << "----- test ostream_iterator ------------------\n";
   test_print();
   std::cout << "----- test SLHA output -----------------------\n";
   test_slha();
   std::cout << "----- test ostream output --------------------\n";
   test_ostream();

   std::cout << '\n';
   std::cout << "===== Summary ================================\n";
   if (errors == 0) {
      std::cout << "All tests PASSED\n";
   } else {
      std::cout << "Failed tests: " << errors << '\n';
   }
   std::cout << "==============================================\n";

   return errors;
}
