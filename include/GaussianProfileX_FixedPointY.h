#ifndef GAUSSIANPROFILEX_FIXEDPOINTY_H
#define GAUSSIANPROFILEX_FIXEDPOINTY_H

#include "BeamProfile.h"

class GaussianProfileX_FixedPointY : public BeamProfile{
private:
	std::mt19937 rng;
	std::normal_distribution<> distX;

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
	GaussianProfileX_FixedPointY(double sigmaX, uint64_t seed)
		: rng(seed),
		distX(0.,sigmaX)
	{
		parX = sigmaX;
		parY = 0.;
	}

	std::pair<double,double> Sample() override {
		return {distX(rng), 0.};
	}

	std::pair<double, double> Sample(uint64_t seed) override {
		seedRng(seed);
		return {distX(rng), 0.};
	}

	TString ToString() const override {
		return "GaussianProfileX_FixedPointY";
	}
};

#endif//GAUSSIANPROFILEX_FIXEDPOINTY_H