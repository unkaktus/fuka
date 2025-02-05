/*
 * Copyright 2025
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 *
 * Author:
 * Ivan Markin <git@unkaktus.art>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "Configurator/config_bco.hpp"
#include "kadath.hpp"
#include "EOS/EOS.hh"
#include "EOS/standalone/tov.hh"

using namespace Kadath;
using namespace Kadath::Margherita;
using namespace Kadath::FUKA_Config;

template <typename TOV>
void print_TOV_data(TOV tov)
{
  std::cout << std::setprecision(12);
  std::cout << " Central pressure: " << tov.press_c << std::endl;
  std::cout << " Central density: " << tov.rhoc << std::endl;
  std::cout << " Mass: " << tov.mass << std::endl;
  std::cout << " Baryon mass: " << tov.baryon_mass << std::endl;
  std::cout << " Radius: " << tov.arealr << std::endl;
  std::cout << " Isotropic Radius: " << tov.radius << std::endl;
  std::cout << " Love number k2: " << tov.tidal_love_k2 << std::endl;
  std::cout << " Compactness: " << tov.mass / tov.arealr << std::endl;
  double Lambda = (2. / 3.) * tov.tidal_love_k2 * pow(tov.arealr / tov.mass, 5.);
  std::cout << " Tidal deformability: " << Lambda << std::endl;
}

int main(int argc, char **argv)
{
  kadath_config_boost<BCO_NS_INFO> bconfig;
  std::string input_filename = std::string{argv[1]};

  bconfig.set_filename(input_filename);
  bconfig.open_config();

  const double h_cut = bconfig.eos<double>(HCUT);
  const std::string eos_file = bconfig.eos<std::string>(EOSFILE);
  const std::string eos_type = bconfig.eos<std::string>(EOSTYPE);

  if (eos_type == "Cold_PWPoly")
  {
    using eos_t = Kadath::Margherita::Cold_PWPoly;
    EOS<eos_t, PRESSURE>::init(eos_file, h_cut);

    auto tov = std::make_unique<MargheritaTOV<eos_t>>();
    // tov->solve_for_MADM(bconfig(MADM));
    tov->solve_for_Mb(bconfig(MB));
    print_TOV_data(*tov);
  }
  else if (eos_type == "Cold_Table")
  {
    using eos_t = Kadath::Margherita::Cold_Table;
    const int interp_pts = (bconfig.eos<int>(INTERP_PTS) == 0) ? 2000 : bconfig.eos<int>(INTERP_PTS);
    EOS<eos_t, PRESSURE>::init(eos_file, h_cut, interp_pts);

    auto tov = std::make_unique<MargheritaTOV<eos_t>>();
    // tov->solve_for_MADM(bconfig(MADM));
    tov->solve_for_Mb(bconfig(MB));
    print_TOV_data(*tov);
  }
  else
  {
    std::cerr << eos_type << " is not recognized.\n";
    std::_Exit(EXIT_FAILURE);
  }

  return EXIT_SUCCESS;
}
