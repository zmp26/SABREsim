#ifndef GAUSSIAN_PROFILE_H
#define GAUSSIAN_PROFILE_H

#include "BeamProfile.h"

class GaussianProfile : public BeamProfile {
private:
	std::mt19937 rng;
	std::normal_distribution<> distX;
	std::normal_distribution<> distY;

	void seedRng(uint64_t seed) {
		if (seed == 0) {
			std::random_device rd;
			std::seed_seq seq{rd(), rd(), rd(), rd()};
			rng.seed(seq);
		} else {
			std::seed_seq seq{
				static_cast<uint32_t>(seed & 0xffffffffULL),
				static_cast<uint32_t>((seed >> 32) & 0xffffffffULL)
			};
			rng.seed(seq);
		}
	}

public:
	GaussianProfile(double sigmaX, double sigmaY, uint64_t seed)
		: rng(seed),
		  distX(0.,sigmaX),
		  distY(0.,sigmaY)
	{
		parX = sigmaX;
		parY = sigmaY;
	}

	std::pair<double, double> Sample() override {
		return {distX(rng), distY(rng)};
	}

	std::pair<double, double> Sample(uint64_t seed) override {
		seedRng(seed);
		return {distX(rng), distY(rng)};
	}

	TString ToString() const override{
		return "GaussianProfile";
	}

};

#endif //GAUSSIAN_PROFILE_H