#ifndef UNIFORM_PROFILE_H
#define UNIFORM_PROFILE_H

#include "BeamProfile.h"

class UniformProfile : public BeamProfile {
private:
	std::mt19937 rng;
	std::uniform_real_distribution<> distX;
	std::uniform_real_distribution<> distY;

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
	UniformProfile(double xmax, double ymax, unsigned int seed = std::random_device{}())
		: rng(seed),
		  distX(-xmax, xmax),
		  distY(-ymax,ymax)
	{
		parX = xmax;
		parY = ymax;
	}

	std::pair<double, double> Sample() override {
		return {distX(rng), distY(rng)};
	}

	std::pair<double, double> Sample(uint64_t seed) override {
		seedRng(seed);
		return {distX(rng), distY(rng)};
	}

	TString ToString() const override{
		return "UniformProfile";
	}
};

#endif //UNIFORM_PROFILE_H