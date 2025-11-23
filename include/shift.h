#ifndef SHIFT_H_INCLUDED
#define SHIFT_H_INCLUDED

#include <cmath>

class Shift_t
{
public:
	Shift_t() : degree{0}
	{}
	
	Shift_t(std::size_t degree) : degree{degree}
	{	
		if(degree == 1)
		{
			this->stencil_amount = 2;
		}
		else if(degree % 2 == 0)
		{
			this->stencil_amount = 3;
		}
		else if(degree % 2 != 0)
		{
			this->stencil_amount = 4;
		}
		else
		{
			this->stencil_amount = 1;
		}
	}

	std::size_t get_stencil_amount() const
	{
		return this->stencil_amount;
	}

	std::size_t get_l(std::size_t index) const
	{
		switch(stencil_amount)
		{
		case 2:
			switch(index)
			{
			case 0:
				return this->degree;
			case 1:
				return 0;
			default:
				return 9999999;
			}
		case 3:
			switch(index)
			{
			case 0:
				return this->degree / 2;
			case 1:
				return this->degree;
			case 2:
				return 0;
			default:
				return 9999999;
			}
		case 4:
			switch(index)
			{
			case 0:
				return std::floor(this->degree / 2) + 1;
			case 1:
				return std::floor(this->degree / 2);
			case 2:
				return this->degree;
			case 3:
				return 0;
			default:
				return 9999999;
			}
		default:
			return 0;
		}
	}

private:
	std::size_t degree;
	std::size_t stencil_amount;
};

#endif