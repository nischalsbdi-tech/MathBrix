#include <cmath>
#include <cstdio>
using namespace std;

int main() {
    double x[] = {0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4};  // hours
    double y[] = {0,   0, 0,   1, 0,   1, 1,   1};  // pass = 1
    double w = 0, b = 0;

    for (int epoch = 0; epoch < 5000; ++epoch) {
        double dw = 0, db = 0;
        for (int i = 0; i < 8; ++i) {
            double p = 1 / (1 + exp(-(w * x[i] + b)));  
            dw += (p - y[i]) * x[i];                    
            db += (p - y[i]);
        }
        w -= 0.1 * dw / 8;                              
        b -= 0.1 * db / 8;
    }

    printf("w=%.3f b=%.3f\n", w, b);
    printf("P(pass | 3 hours) = %.3f\n", 1 / (1 + exp(-(w * 3 + b))));
}