/* check_map A.scc B.scc eps MAP
 * Diagnostic: is the generator lift in MAP (lines "COL ROW": generator COL of A
 * maps with coefficient 1 to generator ROW of B) a homomorphism A -> B(eps)
 * according to grlina, and is it nonzero modulo the relations of B(eps)?
 * Also reports support violations (a target generator not below its source).
 */
#include <grlina/graded_linalg.hpp>
#include <fstream>
#include <iostream>

using namespace graded_linalg;
using Matrix = R2GradedSparseMatrix<int>;
using Mod = Module<Matrix>;

int main(int argc, char** argv) {
    if (argc != 5) { std::cerr << "usage: check_map A.scc B.scc eps MAP\n"; return 2; }
    auto A = std::make_shared<Mod>(std::string(argv[1]), false);
    auto Be = std::make_shared<Mod>(std::string(argv[2]), false);
    A->presentation().compatibly_sorted = true;
    Be->presentation().compatibly_sorted = true;
    const double eps = std::stod(argv[3]);
    Be->shift(epsilon_diagonal(Be->presentation(), eps));
    const auto& PA = A->presentation();
    const auto& PB = Be->presentation();
    std::vector<std::vector<int>> cols(PA.get_num_rows());
    std::ifstream in(argv[4]);
    for (int c, r; in >> c >> r;) cols[c].push_back(r);
    Matrix f = empty_matrix_like(PB, PA.get_num_rows(), PB.get_num_rows());
    set_geometric_degrees(f, geometric_row_degrees(PA), geometric_row_degrees(PB));
    int bad_support = 0;
    for (int c = 0; c < int(cols.size()); ++c) {
        std::sort(cols[c].begin(), cols[c].end());
        for (int r : cols[c]) {
            f.append_entry(c, r);
            if (!Degree_traits<r2degree>::smaller_equal(PB.row_degrees[r], PA.row_degrees[c])) ++bad_support;
        }
    }
    Matrix src = PA;
    src.compute_rows_forward();
    std::cout << "support violations: " << bad_support << "\n";
    std::cout << "is_homomorphism: " << is_homomorphism(src, PB, f) << "\n";
    std::vector<Homomorphism<Matrix>> maps;
    maps.emplace_back(A, Be, f);
    using Storage = vec<vec<std::ptrdiff_t>>;
    auto coeff = homomorphism_coefficients<Storage>(maps);
    std::cout << "normal form entries: " << coeff.column(0).size() << "\n";
    return 0;
}
