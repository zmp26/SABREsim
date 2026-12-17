#ifndef GAUSSIANPROFILEY_FIXEDPOINTX_H
#define GAUSSIANPROFILEY_FIXEDPOINTX_H

#include "BeamProfile.h"

class GaussianProfileY_FixedPointX : public BeamProfile{
private:
	std::mt19937 rng;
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
	GaussianProfileY_FixedPointX(double sigmaY, uint64_t seed)
		: rng(seed),
		distY(0.,sigmaY)
	{
		parX = 0.;
		parY = sigmaY;
	}

	std::pair<double,double> Sample() override {
		return {0.,distY(rng)};
	}

	std::pair<double, double> Sample(uint64_t seed) override {
		seedRng(seed);
		return {0., distY(rng)};
	}

	TString ToString() const override {
		return "GaussianProfileY_FixedPointX";
	}
};

#endif//GAUSSIANPROFILEY_FIXEDPOINTX_H