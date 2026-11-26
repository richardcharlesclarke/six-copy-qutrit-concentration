// Exhaustive six-copy qutrit yield verifier, C++17 and the standard library.
// c++ -O3 -std=c++17 verify_all_paulis.cpp -o verify_all_paulis
// ./verify_all_paulis
//
// In one nontrivial collective sector, three Haar-orthogonal input columns
// U,V,W suffice. U must vanish on every accepted leaf. The other two columns
// have Haar weights 3/1680 and 2/1680 per squared coefficient. Starting from
// four logical qutrits, the search tries every projective Pauli at each of
// three informative measurements, independently for every preceding outcome.
// There is no orbit reduction. All arithmetic is integral.

#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

namespace {

constexpr std::array<int, 5> powers_of_three{1, 3, 9, 27, 81};

// Vectors over F_3 use little-endian ternary digits.
int digit(int vector, int coordinate) {
    return vector / powers_of_three[coordinate] % 3;
}

int first_nonzero(int vector) {
    int pivot = 0;
    while (vector % 3 == 0) {
        vector /= 3;
        ++pivot;
    }
    return pivot;  // the caller has already excluded zero
}

int dot(int left, int right, int dimension) {
    int sum = 0;
    for (int i = 0; i < dimension; ++i) {
        sum += digit(left, i) * digit(right, i);
    }
    return sum % 3;
}

int translate(int point, int direction, int scale, int dimension) {
    int result = 0;
    for (int i = 0; i < dimension; ++i) {
        const int value = digit(point, i) + scale * digit(direction, i);
        result += (value % 3) * powers_of_three[i];
    }
    return result;
}

int erase_digit(int value, int pivot) {
    const int radix = powers_of_three[pivot];
    return value % radix + radix * (value / (3 * radix));
}

int insert_zero(int value, int pivot) {
    const int radix = powers_of_three[pivot];
    return value % radix + 3 * radix * (value / radix);
}

// a + b*w, with w^2 = -1-w.
struct Eisenstein {
    int a = 0;
    int b = 0;

    Eisenstein rotate(int exponent) const {
        if (exponent == 1) return {-b, a - b};
        if (exponent == 2) return {b - a, -a};
        return *this;
    }

    int norm_squared() const {
        return a * a - a * b + b * b;
    }
};

Eisenstein operator+(Eisenstein left, Eisenstein right) {
    return {left.a + right.a, left.b + right.b};
}

struct Row {
    Eisenstein v, w;

    Row rotate(int exponent) const {
        return {v.rotate(exponent), w.rotate(exponent)};
    }

    int haar_weight() const {
        return 3 * v.norm_squared() + 2 * w.norm_squared();
    }

    bool equals_multiple(Row other, int scale) const {
        return v.a == scale * other.v.a && v.b == scale * other.v.b &&
               w.a == scale * other.w.a && w.b == scale * other.w.b;
    }
};

Row operator+(Row left, Row right) {
    return {left.v + right.v, left.w + right.w};
}

// The same phase must work for BOTH columns. This tests the ray identity
// simultaneously for every input state, including arbitrary superpositions.
bool matches_phase_multiple(Row left, Row right, int scale) {
    for (int exponent = 0; exponent < 3; ++exponent) {
        if (left.equals_multiple(right.rotate(exponent), scale)) return true;
    }
    return false;
}

constexpr int absent = -1;

template<int Size>
struct State {
    std::array<Row, Size> rows{};
    int u_point = absent;
};

int terminal_score(const State<3>& state) {
    if (state.u_point != absent) return 0;

    std::array<Row, 3> nonzero;
    int count = 0;
    for (Row row : state.rows) {
        if (!row.equals_multiple({}, 1)) nonzero[count++] = row;
    }

    // The nine two-supported Norrell rays have relative phase 1,w, or w^2.
    if (count == 2 && matches_phase_multiple(nonzero[0], nonzero[1], 1)) {
        return 2 * nonzero[0].haar_weight();
    }

    // The other 27 rays are (2,-1,-1) up to permutation, independent cubic
    // phases, and overall scale. Their two smaller entries have equal norm.
    if (count == 3) {
        for (int large = 0; large < 3; ++large) {
            const Row small = nonzero[(large + 1) % 3];
            const Row other = nonzero[(large + 2) % 3];
            if (matches_phase_multiple(nonzero[large], small, -2) &&
                matches_phase_multiple(other, small, 1)) {
                return 6 * small.haar_weight();
            }
        }
    }
    return 0;
}

struct Fiber {
    std::array<int, 3> index{};
    std::array<int, 3> phase{};
};

struct Measurement {
    int shift;
    std::array<std::array<Fiber, 27>, 3> fibers{};
    std::array<std::array<int, 81>, 3> point_image{};
};

std::array<std::vector<Measurement>, 5> measurements;

void enumerate_measurements(int n) {
    const int size = powers_of_three[n];
    for (int shift = 0; shift < size; ++shift) {
        for (int clock = 0; clock < size; ++clock) {
            // (s,z) and (2s,2z) encode the same measurement up to relabelling.
            // Visit each projective direction once with first nonzero digit 1.
            const int leading = shift == 0 ? clock : shift;
            if (leading == 0 || digit(leading, first_nonzero(leading)) != 1) continue;

            Measurement test;
            test.shift = shift;
            for (auto& outcome : test.point_image) outcome.fill(absent);
            const int pivot = first_nonzero(leading);
            if (shift == 0) {
                // Recover the original pivot coordinate from z.x = outcome.
                for (int point = 0; point < size; ++point) {
                    const int outcome = dot(clock, point, n);
                    const int child = erase_digit(point, pivot);
                    test.fibers[outcome][child].index[0] = point;
                    test.point_image[outcome][point] = child;
                }
            } else {
                // Each affine line b+t*s has one b with pivot coordinate zero.
                // For eigenvalue w^o of X^s Z^z, its eigenbra at b+t*s has
                // phase (o-z.b)*t - binom(t,2)*(z.s), divided by sqrt(3).
                const int zs = dot(clock, shift, n);
                for (int child = 0; child < size / 3; ++child) {
                    const int base = insert_zero(child, pivot);
                    const int zb = dot(clock, base, n);
                    for (int outcome = 0; outcome < 3; ++outcome) {
                        Fiber& fiber = test.fibers[outcome][child];
                        for (int t = 0; t < 3; ++t) {
                            const int point = translate(base, shift, t, n);
                            const int phase = (outcome - zb) * t - (t == 2 ? zs : 0);
                            fiber.index[t] = point;
                            fiber.phase[t] = (phase + 9) % 3;
                            test.point_image[outcome][point] = child;
                        }
                    }
                }
            }
            measurements[n].push_back(test);
        }
    }
    if (measurements[n].size() != static_cast<std::size_t>((size * size - 1) / 2)) {
        throw std::logic_error("incorrect count of projective Pauli measurements");
    }
}

template<int Size>
State<Size / 3> project(const State<Size>& state, const Measurement& test,
                        int outcome, int child_u) {
    State<Size / 3> child;
    child.u_point = child_u;
    for (int i = 0; i < Size / 3; ++i) {
        const Fiber& fiber = test.fibers[outcome][i];
        Row result = state.rows[fiber.index[0]];
        if (test.shift != 0) {
            result = result + state.rows[fiber.index[1]].rotate(fiber.phase[1]) +
                     state.rows[fiber.index[2]].rotate(fiber.phase[2]);
        }
        child.rows[i] = result;
    }
    return child;
}

template<int Size>
int best_score(const State<Size>& state, int n);

template<int Size>
int measurement_score(const State<Size>& state, int n, const Measurement& test) {
    int score = 0;
    for (int outcome = 0; outcome < 3; ++outcome) {
        // U starts at a single point. A diagonal test keeps or kills that
        // point. A nondiagonal test sends it to one point with nonzero phase
        // in each outcome. No second term can cancel that phase.
        const int child_u = state.u_point == absent ? absent :
                            test.point_image[outcome][state.u_point];
        if constexpr (Size == 9) {
            if (child_u != absent) continue;
        }
        const auto child = project(state, test, outcome, child_u);
        if constexpr (Size == 9) {
            score += terminal_score(child);
        } else {
            score += best_score(child, n - 1);
        }
    }

    // Every level contributes a common factor of 3 to the integer score.
    // The omitted 1/sqrt(3) for nondiagonal measurements cancels that factor
    // in squared norms. The final sector denominator is 27*1680.
    return test.shift == 0 ? 3 * score : score;
}

template<int Size>
int best_score(const State<Size>& state, int n) {
    int best = 0;
    for (const Measurement& test : measurements[n]) {
        best = std::max(best, measurement_score(state, n, test));
    }
    return best;
}

State<81> initial_state() {
    State<81> state;
    state.u_point = 0;
    for (int point = 0; point < 81; ++point) {
        // Representative (0,x1,x2,x3,x4,-sum xj) of the common-shift orbit.
        std::array<int, 3> counts{1, 0, 0};
        int sum = 0;
        for (int i = 0; i < 4; ++i) {
            const int value = digit(point, i);
            ++counts[value];
            sum += value;
        }
        ++counts[(12 - sum) % 3];

        for (int label = 0; label < 3; ++label) {
            const Eisenstein phase = Eisenstein{1, 0}.rotate((3 - label) % 3);
            if (counts[label] == 0 && counts[(label + 1) % 3] == 3) {
                state.rows[point].v = phase;  // type 330, indexed by missing label
            }
            if (counts[label] == 4) {
                state.rows[point].w = phase;  // type 411, indexed by majority label
            }
        }
    }

    int v_norm = 0, w_norm = 0;
    for (Row row : state.rows) {
        v_norm += row.v.norm_squared();
        w_norm += row.w.norm_squared();
    }
    if (v_norm != 20 || w_norm != 30) throw std::logic_error("incorrect initial columns");
    return state;
}

}  // namespace

int main() {
    for (int n = 2; n <= 4; ++n) enumerate_measurements(n);
    const auto state = initial_state();
    std::map<int, std::array<int, 2>> histogram;
    for (const Measurement& test : measurements[4]) {
        const int score = measurement_score(state, 4, test);
        ++histogram[score][test.shift != 0];
    }
    std::cout << "score\tdiagonal\tnondiagonal\n";
    for (const auto& [score, counts] : histogram) {
        std::cout << score << '\t' << counts[0] << '\t' << counts[1] << '\n';
    }
    const int best = histogram.rbegin()->first;
    std::cout << "Best sector score: " << best << " / (27 * 1680)\n";
    std::cout << "Eight-sector Haar yield: " << 8 * best << " / " << 27 * 1680 << '\n';
    return EXIT_SUCCESS;
}
