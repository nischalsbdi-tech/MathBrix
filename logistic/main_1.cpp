#include <cmath>
#include <cstdio>
#include <vector>
using namespace std;

// Hours studied -> pass (1) or fail (0)
const vector<double> X = {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0};
const vector<double> Y = {0,   0,   0,   1,   0,   1,   1,   1};

// 1. Model: probability of passing
double predict(double x, double w, double b) {
    return 1.0 / (1.0 + exp(-(w * x + b)));
}

// 2. Cost: how wrong the model is
double computeCost(bool useBCE, double w, double b) {
    double total = 0;
    for (size_t i = 0; i < X.size(); ++i) {
        double p = predict(X[i], w, b);
        if (useBCE)
            total -= Y[i] * log(p) + (1 - Y[i]) * log(1 - p);
        else
            total += 0.5 * (p - Y[i]) * (p - Y[i]);
    }
    return total / X.size();
}

// 3. Gradient: which way the cost increases
void computeGradient(bool useBCE, double w, double b, double& dw, double& db) {
    dw = db = 0;
    for (size_t i = 0; i < X.size(); ++i) {
        double p = predict(X[i], w, b);
        double err = p - Y[i];
        if (!useBCE) err *= p * (1 - p);
        dw += err * X[i];
        db += err;
    }
    dw /= X.size();
    db /= X.size();
}

// 4. Training: step downhill repeatedly
void train(bool useBCE, double& w, double& b, double lr = 0.1, int epochs = 5000) {
    for (int epoch = 0; epoch < epochs; ++epoch) {
        double dw, db;
        computeGradient(useBCE, w, b, dw, db);
        w -= lr * dw;
        b -= lr * db;
    }
}

// 5. One experiment: train and report
void runExperiment(bool useBCE, double w, double b) {
    printf("\n%s, start w=%g\n", useBCE ? "Cross-entropy" : "Squared error", w);
    printf("cost before: %.4f\n", computeCost(useBCE, w, b));
    train(useBCE, w, b);
    printf("cost after:  %.4f   w=%.3f  b=%.3f\n", computeCost(useBCE, w, b), w, b);
    printf("P(pass | 3 hours) = %.3f\n", predict(3.0, w, b));
}

int main() {
    for (double w0 : {0.0, -5.0}) {
        runExperiment(true,  w0, 0.0);
        runExperiment(false, w0, 0.0);
    }
}