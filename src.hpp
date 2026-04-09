#ifndef SRC_HPP
#define SRC_HPP

#include "fraction.hpp"
#include <utility>

class matrix {
private:
    int m, n;
    fraction **data;

public:
    matrix() {
        m = n = 0;
        data = nullptr;
    }

    matrix(int m_, int n_) {
        if (m_ <= 0 || n_ <= 0) {
            m = 0;
            n = 0;
            data = nullptr;
        } else {
            m = m_;
            n = n_;
            data = new fraction*[m];
            for (int i = 0; i < m; ++i) {
                data[i] = new fraction[n];
                for (int j = 0; j < n; ++j) {
                    data[i][j] = fraction(0);
                }
            }
        }
    }

    matrix(const matrix &obj) {
        if (obj.m <= 0 || obj.n <= 0) {
            m = 0;
            n = 0;
            data = nullptr;
        } else {
            m = obj.m;
            n = obj.n;
            data = new fraction*[m];
            for (int i = 0; i < m; ++i) {
                data[i] = new fraction[n];
                for (int j = 0; j < n; ++j) {
                    data[i][j] = obj.data[i][j];
                }
            }
        }
    }

    matrix(matrix &&obj) noexcept {
        m = obj.m;
        n = obj.n;
        data = obj.data;
        obj.m = 0;
        obj.n = 0;
        obj.data = nullptr;
    }

    ~matrix() {
        if (data != nullptr) {
            for (int i = 0; i < m; ++i) {
                delete[] data[i];
            }
            delete[] data;
        }
    }

    matrix &operator=(const matrix &obj) {
        if (this == &obj) return *this;
        if (data != nullptr) {
            for (int i = 0; i < m; ++i) {
                delete[] data[i];
            }
            delete[] data;
        }
        if (obj.m <= 0 || obj.n <= 0) {
            m = 0;
            n = 0;
            data = nullptr;
        } else {
            m = obj.m;
            n = obj.n;
            data = new fraction*[m];
            for (int i = 0; i < m; ++i) {
                data[i] = new fraction[n];
                for (int j = 0; j < n; ++j) {
                    data[i][j] = obj.data[i][j];
                }
            }
        }
        return *this;
    }

    matrix &operator=(matrix &&obj) noexcept {
        if (this == &obj) return *this;
        if (data != nullptr) {
            for (int i = 0; i < m; ++i) {
                delete[] data[i];
            }
            delete[] data;
        }
        m = obj.m;
        n = obj.n;
        data = obj.data;
        obj.m = 0;
        obj.n = 0;
        obj.data = nullptr;
        return *this;
    }

    fraction &operator()(int i, int j) {
        if (i < 1 || i > m || j < 0 || j >= n) {
            throw matrix_error();
        }
        return data[i - 1][j];
    }

    friend matrix operator*(const matrix &lhs, const matrix &rhs) {
        if (lhs.n != rhs.m) {
            throw matrix_error();
        }
        matrix res(lhs.m, rhs.n);
        for (int i = 0; i < lhs.m; ++i) {
            for (int j = 0; j < rhs.n; ++j) {
                fraction sum(0);
                for (int k = 0; k < lhs.n; ++k) {
                    sum = sum + lhs.data[i][k] * rhs.data[k][j];
                }
                res.data[i][j] = sum;
            }
        }
        return res;
    }

    matrix transposition() {
        if (m == 0 || n == 0) {
            throw matrix_error();
        }
        matrix res(n, m);
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < n; ++j) {
                res.data[j][i] = data[i][j];
            }
        }
        return res;
    }

    fraction determination() {
        if (m != n || m == 0) {
            throw matrix_error();
        }
        matrix tmp(*this);
        fraction det(1);
        for (int i = 0; i < n; ++i) {
            int pivot = i;
            for (int j = i; j < n; ++j) {
                if (!(tmp.data[j][i] == fraction(0))) {
                    pivot = j;
                    break;
                }
            }
            if (tmp.data[pivot][i] == fraction(0)) {
                return fraction(0);
            }
            if (pivot != i) {
                std::swap(tmp.data[i], tmp.data[pivot]);
                det = det * fraction(-1);
            }
            det = det * tmp.data[i][i];
            fraction inv = fraction(1) / tmp.data[i][i];
            for (int j = i + 1; j < n; ++j) {
                fraction factor = tmp.data[j][i] * inv;
                for (int k = i; k < n; ++k) {
                    tmp.data[j][k] = tmp.data[j][k] - factor * tmp.data[i][k];
                }
            }
        }
        return det;
    }

    int get_m() const { return m; }
    int get_n() const { return n; }

    void set(int r, int c, fraction val) {
        data[r][c] = val;
    }

    matrix remove_row_col(int r1, int c1, int r2 = -1, int c2 = -1) const {
        int new_m = m - 1 - (r2 != -1 ? 1 : 0);
        int new_n = n - 1 - (c2 != -1 ? 1 : 0);
        if (new_m <= 0 || new_n <= 0) {
            return matrix(0, 0);
        }
        matrix res(new_m, new_n);
        int curr_i = 0;
        for (int i = 0; i < m; ++i) {
            if (i == r1 || i == r2) continue;
            int curr_j = 0;
            for (int j = 0; j < n; ++j) {
                if (j == c1 || j == c2) continue;
                res.data[curr_i][curr_j] = data[i][j];
                curr_j++;
            }
            curr_i++;
        }
        return res;
    }
};

class resistive_network {
private:
    int interface_size, connection_size;
    matrix adjacency, conduction;

public:
    resistive_network(int interface_size_, int connection_size_, int from[], int to[], fraction resistance[]) {
        interface_size = interface_size_;
        connection_size = connection_size_;
        adjacency = matrix(connection_size, interface_size);
        conduction = matrix(connection_size, connection_size);
        for (int i = 0; i < connection_size; ++i) {
            adjacency(i + 1, from[i] - 1) = fraction(1);
            adjacency(i + 1, to[i] - 1) = fraction(-1);
            conduction(i + 1, i) = fraction(1) / resistance[i];
        }
    }

    ~resistive_network() = default;

    fraction get_equivalent_resistance(int interface_id1, int interface_id2) {
        if (interface_id1 == interface_id2) return fraction(0);
        matrix M = adjacency.transposition() * conduction * adjacency;
        int i = interface_id1 - 1;
        int j = interface_id2 - 1;
        matrix Mi = M.remove_row_col(i, i);
        matrix Mij = M.remove_row_col(i, i, j, j);
        
        fraction det_Mi = Mi.determination();
        fraction det_Mij;
        if (Mij.get_m() == 0) {
            det_Mij = fraction(1);
        } else {
            det_Mij = Mij.determination();
        }
        
        return det_Mij / det_Mi;
    }

    fraction get_voltage(int id, fraction current[]) {
        if (id == interface_size) return fraction(0);
        matrix M = adjacency.transposition() * conduction * adjacency;
        int n_idx = interface_size - 1;
        int i_idx = id - 1;
        
        matrix Mn = M.remove_row_col(n_idx, n_idx);
        fraction det_Mn = Mn.determination();
        
        matrix M_ni = M;
        for (int k = 0; k < interface_size; ++k) {
            M_ni.set(k, i_idx, current[k]);
        }
        matrix M_ni_n = M_ni.remove_row_col(n_idx, n_idx);
        
        fraction det_M_ni_n;
        if (M_ni_n.get_m() == 0) {
            det_M_ni_n = fraction(1);
        } else {
            det_M_ni_n = M_ni_n.determination();
        }
        
        return det_M_ni_n / det_Mn;
    }

    fraction get_power(fraction voltage[]) {
        matrix U(interface_size, 1);
        for (int i = 0; i < interface_size; ++i) {
            U.set(i, 0, voltage[i]);
        }
        
        matrix u_w = adjacency * U;
        
        fraction P(0);
        for (int i = 0; i < connection_size; ++i) {
            fraction u_wi = u_w(i + 1, 0);
            fraction C_ii = conduction(i + 1, i);
            P = P + u_wi * u_wi * C_ii;
        }
        return P;
    }
};

#endif //SRC_HPP